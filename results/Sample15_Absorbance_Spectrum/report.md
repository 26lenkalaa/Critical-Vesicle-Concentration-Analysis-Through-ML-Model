# CVC analysis: Sample15_Absorbance_Spectrum.csv

- Grouping: plate_map (`cvc_project.yaml`)
- Ratio: A(565 nm) / A(503 nm), baseline-subtracted at 600 nm (auto-selected pair: 496/567 nm)

Concentrations are not confirmed, so breakpoints are reported as well positions, not mM.

## rows_GH_replicates (replicate)

**replicates: mean ratio 6.4608, CV 1.3%**

| index | well | ratio |
|---|---|---|
| 0 | G01 | 6.4129 |
| 1 | G02 | 6.5569 |
| 2 | G03 | 6.4125 |

## replace_smi5_fm_finetune_concentrations (series)

**transition between well G12 (index 1) and well G11 (index 2)**

Breakpoint confidence: low (best pre-transition R² None)

| index | well | ratio |
|---|---|---|
| 0 | H01 | 0.9168 |
| 1 | G12 | 2.233 |
| 2 | G11 | 1.3684 |
| 3 | G10 | 2.4135 |
| 4 | G09 | 4.8919 |
| 5 | G08 | 4.7302 |
| 6 | G07 | 5.4709 |
| 7 | G06 | 5.5441 |
| 8 | G05 | 5.5511 |
| 9 | G04 | 5.7322 |

R² as points are added: 2: 0.114

## rows_GH_baseline (baseline)

**baseline: mean ratio 0.5723**

_flat across all nine wells by design (control group)_

| index | well | ratio |
|---|---|---|
| 0 | H02 | 1.2301 |
| 1 | H03 | 0.7282 |
| 2 | H04 | 0.3723 |
| 3 | H05 | 0.6302 |
| 4 | H06 | 0.8451 |
| 5 | H07 | 0.3559 |
| 6 | H08 | 0.3205 |
| 7 | H09 | 0.3297 |
| 8 | H10 | 0.339 |

## AI review

_skipped: no ANTHROPIC_API_KEY configured_
