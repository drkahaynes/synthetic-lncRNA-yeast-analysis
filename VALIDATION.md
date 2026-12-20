# Numerical validation

The consolidated scripts were run on the archived full combinatorial screen (28 Excel workbooks: 27 lncRNA arrays and KSY2none control) and the previously organized four-sheet focused RepA workbook. Results were compared by sample/strain identity, carbon source, replicate label and threshold, as applicable, against the previously exported tables. Missing values were compared as missing, not zero. The numeric absolute tolerance was 1 × 10⁻⁸; all differences were below this tolerance.

Validation performed 2026-12-19 with Python 3.12.16 and openpyxl 3.1.5.

| Archived output | Entries compared | Mismatches | Maximum absolute numerical difference |
|---|---:|---:|---:|
| Crossing times, 7 thresholds × 3,696 curve slots | 25,872 | 0 | 0 |
| Curve status | 3,696 | 0 | — |
| All replicate AUCs | 3,696 | 0 | 0 |
| Threshold summary (counts, mean, SD) | 34,496 | 0 | 0 |
| ΔT summary (counts, means, ΔT, status) | 34,496 | 0 | 0 |
| Interaction detail (513 strain pairs × 7 fields) | 3,591 | 0 | 2.27 × 10⁻¹³ |
| Figure 5C categorical counts at ±50 min | 135 | 0 | 0 |
| Interaction approximate SE | 513 | 0 | 1.42 × 10⁻¹⁴ |
| Figure 5B top-hit replicate I₀.₄ | 30 | 0 | 2.27 × 10⁻¹³ |
| Figure 3 focused RepA replicate I₀.₄ | 54 | 0 | 2.27 × 10⁻¹³ |
| Supplementary Fig. S3 raw AUC | 132 | 0 | 0 |
| Supplementary Fig. S3 replicate ΔAUC | 66 | 0 | 4.55 × 10⁻¹³ |
| Supplementary Fig. S3 replicate ΔΔAUC | 66 | 0 | 4.55 × 10⁻¹³ |
| Supplementary Fig. S4 raw AUC | 168 | 0 | 2.27 × 10⁻¹³ |
| Supplementary Fig. S4 replicate ΔΔAUC | 84 | 0 | 2.27 × 10⁻¹³ |

Entry counts include blanks and non-numeric status comparisons where appropriate. The 3,696 original screen slots comprised 3,421 complete curves and 275 entirely missing curves. The 27 × 19 retained screen matrix contained 513 cells:

| Category at ±50 min | Count |
|---|---:|
| Positive | 73 |
| Near-zero | 126 |
| Negative | 278 |
| Non-evaluable | 36 |
| Total | 513 |

All eight self-contained tests in `tests/test_pipeline.py` passed, covering interpolation (including exact and initial crossings), irregular time spacing, missing/incomplete/non-crossing cultures, threshold category boundaries, validation of headers/time/duplicate samples, AUC observation-window validation, and end-to-end execution of all four scripts.

## Repeat archive verification

If access to the archived inputs and output tables is available, run the four scripts on the original data as described in README.md (screen and focused RepA datasets in separate result directories). Then run:

```bash
python3 tests/verify_archived_results.py archive_dir results/screen results/fig3
```

The verification script requires these original comparison files in archive_dir:

- replicate_metrics.csv
- threshold_summary.csv
- deltaT_summary.csv
- interaction_details.csv
- Figure6_I04_counts.xlsx
- Fig5B_I04_replicates.xlsx
- Fig3_I04_replicates.xlsx
- FigS3CD_RBP_Sir2_AUC_replicates_delta_double_delta.xlsx
- C_AUC_replicates.csv
- FigS4_D_double_delta_AUC_replicates.csv

The historical Figure6 filenames predate the manuscript renumbering. The raw input archive is KAH_Full_Library_Screen.zip and the focused panel input is KAH_Amotif_panel_growthcurves.xlsx.

## Scope

This verifies the numerical processing against the archived computational outputs, not the correctness of the original sample annotations or the biological interpretation. It does not independently reanalyze the optimized KSY1.v3 experiments, original MS2/MCP assays, GFP time courses, or Prism statistical tests. The code is a consolidated implementation, not a claim to recover every original exploratory code cell. No manuscript raw data or experimental result tables are redistributed with the scripts.
