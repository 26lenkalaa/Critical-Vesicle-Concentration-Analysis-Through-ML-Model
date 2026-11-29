"""
Reusable core for CVC (Critical Vesicle/Micelle Concentration) analysis of
plate-reader absorbance spectra measured with a ratiometric dye.

Pipeline:
    load_spectrum      -> clean numeric wavelength x well table
    select_wavelengths -> one shared low/high wavelength pair for the file
    compute_ratios     -> baseline-subtracted high/low absorbance ratio per well
    build_groups       -> groups from a YAML plate map, or auto-segmentation
    analyze_groups     -> per-group results (R^2 breakpoint for series,
                          spread for replicates, flatness for baselines)
    ai_review          -> optional, non-blocking Claude review of the
                          derived summary statistics (never raw spectra)

See README.md for why each of these steps looks the way it does.
"""

from __future__ import annotations

import json
import os
import re

import numpy as np
import pandas as pd

# ----------------------------- DEFAULTS --------------------------------
BASELINE_NM = 600            # scatter/baseline reference wavelength
LOW_WINDOW = (450, 540)      # free-dye band (peaks ~503 nm in this data)
HIGH_WINDOW = (540, 599)     # vesicle-bound band (peaks ~565 nm in this data)
BLANK_SIGNAL_MAX = 0.01      # wells whose whole spectrum stays below this have no dye
R2_MIN = 0.90                # an R^2 below this is a breakpoint regardless of history
R2_DROP = 0.02               # a drop this large below the best R^2 so far is a breakpoint
REPLICATE_CV_MAX = 0.15      # replicate groups with a higher CV get flagged
AI_MODEL = "claude-opus-5-5"
# ------------------------------------------------------------------------

WELL_ID_RE = re.compile(r"\(([A-H])(\d{1,2})\)")


# ============================== loading ===============================

def load_spectrum(csv_path: str) -> pd.DataFrame:
    """Load a plate-reader CSV, skipping the instrument metadata header.

    Returns a DataFrame indexed by integer wavelength (nm) with one column per
    well, keeping the original column names (e.g. "Un0014 (B05)").
    """
    with open(csv_path, "r", encoding="utf-8-sig") as f:
        lines = f.readlines()
    try:
        header_row = next(i for i, line in enumerate(lines)
                          if line.strip().startswith("Wavelength,"))
    except StopIteration:
        raise ValueError(f"{csv_path}: no 'Wavelength,' header row found") from None

    df = pd.read_csv(csv_path, skiprows=header_row, low_memory=False)
    df = df.loc[:, ~df.columns.astype(str).str.startswith("Unnamed")]
    df = df.apply(pd.to_numeric, errors="coerce")
    df = df.dropna(subset=["Wavelength"]).dropna(axis=0, how="any")
    df["Wavelength"] = df["Wavelength"].round().astype(int)
    return df.set_index("Wavelength").sort_index()


def well_id(column: str) -> str | None:
    """'Un0014 (B05)' -> 'B05'. Returns None if no plate position is present."""
    m = WELL_ID_RE.search(column)
    return f"{m.group(1)}{int(m.group(2)):02d}" if m else None


def plate_order_key(wid: str) -> tuple[str, int]:
    return wid[0], int(wid[1:])


def baseline_subtracted(df: pd.DataFrame, baseline_nm: int = BASELINE_NM) -> pd.DataFrame:
    if baseline_nm not in df.index:
        baseline_nm = df.index.max()
    return df.drop(index=baseline_nm) - df.loc[baseline_nm]


def dye_wells(sub: pd.DataFrame) -> list[str]:
    """Columns with real dye signal; empty/true-blank wells are excluded."""
    return [c for c in sub.columns if sub[c].abs().max() >= BLANK_SIGNAL_MAX]


# ======================= wavelengths and ratios ========================

def select_wavelengths(sub: pd.DataFrame, wells: list[str],
                       low_window=LOW_WINDOW, high_window=HIGH_WINDOW) -> tuple[int, int]:
    """Pick one shared (low, high) wavelength pair for the whole file.

    Within each band, the chosen wavelength is the one with the largest
    spread across wells: that is where the dye's spectral shift actually
    shows up. Using one shared pair (rather than letting every well search
    for its own peak) avoids the artificial ratio = 1.0 floor that per-well
    peak picking produces in wells with no real shift.
    """
    data = sub[wells]
    lo = data.loc[low_window[0]:low_window[1]].std(axis=1).idxmax()
    hi = data.loc[high_window[0]:high_window[1]].std(axis=1).idxmax()
    return int(lo), int(hi)


def compute_ratios(sub: pd.DataFrame, wells: list[str], low_nm: int, high_nm: int) -> pd.Series:
    """Baseline-subtracted A(high) / A(low) per well."""
    low = sub.loc[low_nm, wells]
    high = sub.loc[high_nm, wells]
    return (high / low.where(low != 0)).astype(float)


# ============================== grouping ===============================

def load_plate_map(path: str) -> dict:
    import yaml
    with open(path, "r") as f:
        pm = yaml.safe_load(f)
    for g in pm.get("groups", []):
        if g.get("type") not in ("series", "replicate", "baseline"):
            raise ValueError(f"plate map group {g.get('name')!r}: type must be "
                             f"series, replicate or baseline")
    return pm


def groups_from_plate_map(plate_map: dict, columns_by_well: dict[str, str]) -> list[dict]:
    """Keep only plate-map groups that have wells present in this file.

    A group whose wells are only partly present in the file is marked
    incomplete, as is any group the plate map itself marks incomplete.
    """
    groups = []
    for g in plate_map.get("groups", []):
        wells = [w.upper() for w in g["wells"]]
        present = [w for w in wells if w in columns_by_well]
        if not present:
            continue
        groups.append({
            "name": g["name"],
            "type": g["type"],
            "wells": present,
            "columns": [columns_by_well[w] for w in present],
            "incomplete": bool(g.get("incomplete")) or len(present) < len(wells),
            "missing_wells": [w for w in wells if w not in columns_by_well],
            "note": g.get("note"),
            "source": "plate_map",
        })
    return groups


def _linear_sse(y: np.ndarray) -> float:
    if len(y) < 3:
        return 0.0
    x = np.arange(len(y))
    res = y - np.polyval(np.polyfit(x, y, 1), x)
    return float(res @ res)


def _optimal_segments(y: np.ndarray, min_size: int, penalty: float) -> list[tuple[int, int]]:
    """Optimal piecewise-linear partition (dynamic programming).

    Minimizes total straight-line SSE plus `penalty` per segment, with every
    segment at least `min_size` wells long.
    """
    n = len(y)
    best = [0.0] + [np.inf] * n
    prev = [0] * (n + 1)
    for j in range(min_size, n + 1):
        for i in range(0, j - min_size + 1):
            if np.isinf(best[i]):
                continue
            cost = best[i] + _linear_sse(y[i:j]) + penalty
            if cost < best[j]:
                best[j], prev[j] = cost, i
    if np.isinf(best[n]):
        return [(0, n)]
    segments, j = [], n
    while j > 0:
        segments.append((prev[j], j))
        j = prev[j]
    return segments[::-1]


def auto_segment(ratios: pd.Series, columns_by_well: dict[str, str],
                 min_size: int = 3, penalty_frac: float = 0.1) -> list[dict]:
    """Fallback grouping when no plate map is known.

    Wells are walked in physical plate order (A01, A02, ... B01, ...) and
    split into the contiguous segments that best fit straight lines, with a
    penalty per segment (`penalty_frac` x the squared plate-wide ratio range)
    so noise does not create extra groups. Each segment is then typed:
      - series:    >= 5 wells, strongly monotonic, spans a real ratio range
      - replicate: flat at a shifted (high) ratio
      - baseline:  flat at an unshifted (low) ratio
    This is a heuristic and not a substitute for a real plate map. In
    particular, replicate wells sitting at the same plateau ratio as the
    saturated end of a neighbouring series cannot be told apart from ratios
    alone, so group boundaries can be off by a few wells.
    """
    from scipy.stats import spearmanr

    wells = sorted(columns_by_well, key=plate_order_key)
    cols = [columns_by_well[w] for w in wells]
    y = ratios[cols].to_numpy(dtype=float)
    lo, hi = np.nanpercentile(y, 5), np.nanpercentile(y, 95)
    span = max(hi - lo, 1e-9)

    segments = _optimal_segments(y, min_size, penalty_frac * span ** 2)

    groups = []
    for i, (a, b) in enumerate(sorted(segments)):
        seg_w, seg_c, seg_y = wells[a:b], cols[a:b], y[a:b]
        rho = spearmanr(np.arange(len(seg_y)), seg_y)[0] if len(seg_y) > 2 else 0.0
        if len(seg_y) >= 5 and abs(rho) >= 0.8 and np.ptp(seg_y) >= 0.3 * span:
            gtype = "series"
            if rho < 0:  # orient low -> high concentration (ratio rises with concentration)
                seg_w, seg_c = seg_w[::-1], seg_c[::-1]
        elif np.mean(seg_y) >= lo + 0.5 * span:
            gtype = "replicate"
        else:
            gtype = "baseline"
        groups.append({
            "name": f"auto_segment_{i + 1}",
            "type": gtype,
            "wells": seg_w,
            "columns": seg_c,
            "incomplete": False,
            "missing_wells": [],
            "note": "auto-segmented (no plate map)",
            "source": "auto",
        })
    return groups


# ============================== analysis ===============================

def r_squared(y: np.ndarray) -> float:
    x = np.arange(len(y))
    res = y - np.polyval(np.polyfit(x, y, 1), x)
    tot = float(((y - y.mean()) ** 2).sum())
    return 1.0 if tot == 0 else 1.0 - float(res @ res) / tot


def r2_breakpoint(y_low_to_high, r2_min: float = R2_MIN, r2_drop: float = R2_DROP) -> dict:
    """Deviation-from-linearity breakpoint (the lab's whiteboard method).

    Fit a line to the lowest-concentration points, extend it one point at a
    time and track R^2. The first point that makes R^2 fall below `r2_min`,
    or more than `r2_drop` below the best R^2 seen so far, marks the
    transition. Well index stands in for concentration: R^2 is invariant to
    rescaling evenly spaced x values, so the breakpoint position does not
    depend on the (still unconfirmed) top concentration or dilution spacing.

    Returns the breakpoint index (first post-transition well) or None, the
    R^2 trace, and a confidence label: "high" only if the pre-transition
    linear region has at least 4 points and fits well.
    """
    y = np.asarray(y_low_to_high, dtype=float)
    trace = []
    best = None
    breakpoint = None
    for k in range(3, len(y) + 1):
        r2 = r_squared(y[:k])
        trace.append({"index": k - 1, "r2": round(r2, 4)})
        if r2 < r2_min or (best is not None and r2 < best - r2_drop):
            breakpoint = k - 1
            break
        best = r2 if best is None else max(best, r2)

    if breakpoint is None:
        confidence = "none"
    elif breakpoint >= 4 and best is not None and best >= 0.95:
        confidence = "high"
    else:
        confidence = "low"
    return {"breakpoint_index": breakpoint, "r2_trace": trace,
            "best_pre_transition_r2": None if best is None else round(best, 4),
            "confidence": confidence}


def analyze_groups(groups: list[dict], ratios: pd.Series) -> list[dict]:
    all_r = ratios.to_numpy(dtype=float)
    plate_lo, plate_hi = np.nanpercentile(all_r, 5), np.nanpercentile(all_r, 95)

    results = []
    for g in groups:
        r = ratios[g["columns"]].to_numpy(dtype=float)
        res = {k: g[k] for k in ("name", "type", "wells", "incomplete",
                                 "missing_wells", "note", "source")}
        res["ratios"] = [round(float(v), 4) for v in r]
        res["mean_ratio"] = round(float(np.nanmean(r)), 4)
        res["sd_ratio"] = round(float(np.nanstd(r, ddof=1)), 4) if len(r) > 1 else 0.0
        res["flags"] = []

        if g["type"] == "series" and not g["incomplete"]:
            bp = r2_breakpoint(r)
            res.update(bp)
            i = bp["breakpoint_index"]
            if i is None:
                res["summary"] = "no transition detected"
            else:
                res["summary"] = (f"transition between well {g['wells'][i - 1]} "
                                  f"(index {i - 1}) and well {g['wells'][i]} (index {i})")
        elif g["type"] == "replicate":
            cv = res["sd_ratio"] / res["mean_ratio"] if res["mean_ratio"] else float("nan")
            res["cv"] = round(float(cv), 4)
            if cv > REPLICATE_CV_MAX:
                res["flags"].append(f"replicate CV {cv:.1%} exceeds {REPLICATE_CV_MAX:.0%}")
            res["summary"] = f"replicates: mean ratio {res['mean_ratio']}, CV {cv:.1%}"
        else:
            # baseline groups, and incomplete series that cannot be fit:
            # flag wells that read as shifted relative to the group's floor
            shifted_threshold = np.nanmin(r) + 0.5 * (plate_hi - plate_lo)
            odd = [w for w, v in zip(g["wells"], r) if v > shifted_threshold]
            if odd:
                res["flags"].append(
                    f"wells {', '.join(odd)} read as shifted (high-ratio) inside an "
                    f"otherwise low group; check these wells on the plate")
            if g["type"] == "series":
                res["summary"] = ("incomplete series (wells missing from this file); "
                                  "breakpoint not fit")
            else:
                res["summary"] = f"baseline: mean ratio {res['mean_ratio']}"
        results.append(res)
    return results


# =========================== top-level run =============================

def run_analysis(csv_path: str, plate_map_path: str | None = None,
                 low_nm: int | None = None, high_nm: int | None = None) -> dict:
    df = load_spectrum(csv_path)
    plate_map = load_plate_map(plate_map_path) if plate_map_path else {}
    baseline_nm = int(plate_map.get("baseline_nm", BASELINE_NM))
    sub = baseline_subtracted(df, baseline_nm)

    excluded = {w.upper() for w in plate_map.get("exclude", [])}
    wells = [c for c in dye_wells(sub) if well_id(c) not in excluded]
    no_dye = [c for c in sub.columns if c not in dye_wells(sub)]

    auto_lo, auto_hi = select_wavelengths(sub, wells)
    low_nm = low_nm or plate_map.get("low_nm") or auto_lo
    high_nm = high_nm or plate_map.get("high_nm") or auto_hi
    ratios = compute_ratios(sub, wells, int(low_nm), int(high_nm))

    columns_by_well = {well_id(c): c for c in wells if well_id(c)}
    if plate_map:
        groups = groups_from_plate_map(plate_map, columns_by_well)
        grouped = {w for g in groups for w in g["wells"]}
        ungrouped = sorted(set(columns_by_well) - grouped, key=plate_order_key)
    else:
        groups = auto_segment(ratios, columns_by_well)
        ungrouped = []

    return {
        "file": os.path.basename(csv_path),
        "plate_map": os.path.basename(plate_map_path) if plate_map_path else None,
        "grouping": "plate_map" if plate_map else "auto_segmentation",
        "wavelengths_nm": {"low": int(low_nm), "high": int(high_nm),
                           "baseline": baseline_nm,
                           "auto_selected": {"low": auto_lo, "high": auto_hi}},
        "excluded_wells": sorted(excluded & set(map(well_id, df.columns))),
        "no_dye_wells": [well_id(c) or c for c in no_dye],
        "ungrouped_wells": ungrouped,
        "well_ratios": {well_id(c) or c: round(float(v), 4) for c, v in ratios.items()},
        "groups": analyze_groups(groups, ratios),
    }


# ============================ AI review ================================

AI_SYSTEM_PROMPT = """You review automated results from a critical vesicle/micelle \
concentration (CVC) analysis of plate-reader absorbance spectra measured with a \
ratiometric dye. You receive only derived summary statistics as JSON: per-well \
high/low absorbance ratios, plate-map groups, and R^2 deviation-from-linearity \
breakpoints. Concentrations are not confirmed, so breakpoints are given as well \
positions, never mM.

For each group, give a plain-language read of the result in one or two sentences, \
and point out anything statistically suspicious (non-monotonic series, outlier \
wells, weak breakpoints, noisy replicates). Do not restate every number. Keep the \
whole review under 300 words, as Markdown bullets grouped by group name."""


def ai_review(report: dict) -> dict:
    """Ask Claude for a plain-language review of the derived statistics.

    Deliberately non-blocking: if the `anthropic` package or credentials are
    missing, or the request fails, the deterministic report is unaffected and
    the reason is recorded instead.
    """
    if not (os.environ.get("ANTHROPIC_API_KEY") or os.environ.get("ANTHROPIC_AUTH_TOKEN")):
        return {"status": "skipped", "reason": "no ANTHROPIC_API_KEY configured"}
    try:
        import anthropic
    except ImportError:
        return {"status": "skipped", "reason": "anthropic package not installed"}

    summary = {k: report[k] for k in ("file", "grouping", "wavelengths_nm",
                                      "ungrouped_wells", "groups")}
    try:
        client = anthropic.Anthropic()
        response = client.beta.messages.create(
            model=AI_MODEL,
            max_tokens=16000,
            betas=["server-side-fallback-2026-07-01"],
            fallbacks="default",
            output_config={"effort": "medium"},
            system=AI_SYSTEM_PROMPT,
            messages=[{"role": "user", "content": json.dumps(summary, indent=2)}],
        )
    except anthropic.APIStatusError as e:
        return {"status": "error", "reason": f"API error {e.status_code}: {e.message}"}
    except anthropic.APIConnectionError as e:
        return {"status": "error", "reason": f"connection error: {e}"}

    if response.stop_reason == "refusal":
        return {"status": "error", "reason": "model declined the request"}
    text = "".join(b.text for b in response.content if b.type == "text").strip()
    return {"status": "ok", "model": response.model, "review": text}
