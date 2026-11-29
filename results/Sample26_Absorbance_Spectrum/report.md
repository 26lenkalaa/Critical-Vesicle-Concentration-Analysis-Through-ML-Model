# CVC analysis: Sample26_Absorbance_Spectrum.csv

- Grouping: plate_map (`cvc_project.yaml`)
- Ratio: A(565 nm) / A(503 nm), baseline-subtracted at 600 nm (auto-selected pair: 497/567 nm)
- Excluded / no-dye wells: B10

Concentrations are not confirmed, so breakpoints are reported as well positions, not mM.

## rows_AB_replicates (replicate)

**replicates: mean ratio 5.6068, CV 4.3%**

| index | well | ratio |
|---|---|---|
| 0 | A01 | 5.3839 |
| 1 | A02 | 5.1917 |
| 2 | A03 | 5.5854 |
| 3 | A04 | 5.7449 |
| 4 | A05 | 5.7227 |
| 5 | A06 | 5.7422 |
| 6 | A07 | 5.877 |

## original_concentrations_highprob_replace_smi5 (series)

**transition between well A12 (index 5) and well A11 (index 6)**

Breakpoint confidence: high (best pre-transition R² 0.9884)

| index | well | ratio |
|---|---|---|
| 0 | B05 | 0.4099 |
| 1 | B04 | 1.1681 |
| 2 | B03 | 2.2761 |
| 3 | B02 | 3.7576 |
| 4 | B01 | 4.3286 |
| 5 | A12 | 5.1705 |
| 6 | A11 | 5.301 |
| 7 | A10 | 5.5407 |
| 8 | A09 | 5.5554 |
| 9 | A08 | 5.7816 |

R² as points are added: 2: 0.9884, 3: 0.9794, 4: 0.9834, 5: 0.9863, 6: 0.9644

## rows_AB_partial_series (series, incomplete)

**incomplete series (wells missing from this file); breakpoint not fit**

_continues past B09 into rows that were never uploaded_

> ⚠ wells B07, B08 read as shifted (high-ratio) inside an otherwise low group; check these wells on the plate

| index | well | ratio |
|---|---|---|
| 0 | B06 | 0.3372 |
| 1 | B07 | 5.4856 |
| 2 | B08 | 5.7172 |
| 3 | B09 | 0.3202 |

## AI review

_skipped: no ANTHROPIC_API_KEY configured_
