"""
Command-line entry point for the CVC pipeline.

    python analyze.py data/your_file.csv --plate-map plate_maps/cvc_project.yaml
    python analyze.py data/your_file.csv   # no known plate map, auto-segmented

Writes results/<file stem>/report.json, report.md, ratios.csv and series.png.
"""

from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

import cvc_core


def write_markdown(report: dict, path: str) -> None:
    wl = report["wavelengths_nm"]
    lines = [
        f"# CVC analysis: {report['file']}",
        "",
        f"- Grouping: {report['grouping']}"
        + (f" (`{report['plate_map']}`)" if report["plate_map"] else ""),
        f"- Ratio: A({wl['high']} nm) / A({wl['low']} nm), baseline-subtracted at "
        f"{wl['baseline']} nm (auto-selected pair: {wl['auto_selected']['low']}/"
        f"{wl['auto_selected']['high']} nm)",
    ]
    if report["no_dye_wells"] or report["excluded_wells"]:
        lines.append(f"- Excluded / no-dye wells: "
                     f"{', '.join(sorted(set(report['excluded_wells'] + report['no_dye_wells'])))}")
    if report["ungrouped_wells"]:
        lines.append(f"- Wells not in any plate-map group: {', '.join(report['ungrouped_wells'])}")
    lines.append("")
    lines.append("Concentrations are not confirmed, so breakpoints are reported as well "
                 "positions, not mM.")

    for g in report["groups"]:
        lines += ["", f"## {g['name']} ({g['type']}{', incomplete' if g['incomplete'] else ''})",
                  "", f"**{g['summary']}**"]
        if g.get("confidence"):
            lines.append(f"\nBreakpoint confidence: {g['confidence']} "
                         f"(best pre-transition R² {g['best_pre_transition_r2']})")
        if g.get("note"):
            lines.append(f"\n_{g['note']}_")
        for flag in g["flags"]:
            lines.append(f"\n> ⚠ {flag}")
        lines += ["", "| index | well | ratio |", "|---|---|---|"]
        lines += [f"| {i} | {w} | {r} |" for i, (w, r) in enumerate(zip(g["wells"], g["ratios"]))]
        if g.get("r2_trace"):
            lines.append("\nR² as points are added: " +
                         ", ".join(f"{t['index']}: {t['r2']}" for t in g["r2_trace"]))

    with open(path, "w") as f:
        f.write("\n".join(lines) + "\n")


def plot_series(report: dict, path: str) -> bool:
    series = [g for g in report["groups"] if g["type"] == "series" and not g["incomplete"]]
    if not series:
        return False
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(len(series), 1, figsize=(7, 3.6 * len(series)), squeeze=False)
    for ax, g in zip(axes[:, 0], series):
        x = range(len(g["ratios"]))
        ax.plot(x, g["ratios"], "o-", color="#2b6cb0")
        ax.set_xticks(list(x))
        ax.set_xticklabels(g["wells"], rotation=45, fontsize=8)
        bp = g.get("breakpoint_index")
        if bp is not None:
            ax.axvline(bp - 0.5, color="#c53030", linestyle="--",
                       label=f"transition ({g['confidence']} confidence)")
            ax.legend(loc="lower right", fontsize=8)
        ax.set_title(g["name"], fontsize=10)
        ax.set_ylabel("A(high) / A(low)")
    axes[-1, 0].set_xlabel("well, lowest → highest concentration")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return True


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description="CVC analysis of a plate-reader absorbance spectrum CSV")
    p.add_argument("csv", nargs="+", help="spectrum CSV file(s)")
    p.add_argument("--plate-map", help="YAML plate map; omit to auto-segment wells")
    p.add_argument("--low-nm", type=int, help="override the low (free-dye) wavelength")
    p.add_argument("--high-nm", type=int, help="override the high (bound-dye) wavelength")
    p.add_argument("--out", default="results", help="output directory (default: results)")
    args = p.parse_args(argv)

    for csv_path in args.csv:
        report = cvc_core.run_analysis(csv_path, args.plate_map, args.low_nm, args.high_nm)

        out_dir = os.path.join(args.out, os.path.splitext(os.path.basename(csv_path))[0])
        os.makedirs(out_dir, exist_ok=True)
        with open(os.path.join(out_dir, "report.json"), "w") as f:
            json.dump(report, f, indent=2)
        pd.Series(report["well_ratios"], name="ratio").rename_axis("well").to_csv(
            os.path.join(out_dir, "ratios.csv"))
        write_markdown(report, os.path.join(out_dir, "report.md"))
        plotted = plot_series(report, os.path.join(out_dir, "series.png"))

        print(f"\n{report['file']}  (ratio {report['wavelengths_nm']['high']}/"
              f"{report['wavelengths_nm']['low']} nm, {report['grouping']})")
        for g in report["groups"]:
            flag = "  [!] " + "; ".join(g["flags"]) if g["flags"] else ""
            print(f"  {g['name']:48s} {g['type']:9s} {g['summary']}{flag}")
        print(f"  -> {out_dir}/" + (" (with series.png)" if plotted else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main())
