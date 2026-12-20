# Synthetic lncRNA–yeast growth-curve analysis

Python scripts for quantitative analysis of OD600 growth curves from engineered yeast strains expressing synthetic lncRNA arrays (KSY2) and RNA-binding protein–Sir2 fusions (KSY1).

The workflow calculates first threshold-crossing times, carbon-source-dependent growth delays, additive interaction contrasts, and area under the growth curve (AUC). Outputs are CSV tables suitable for import into GraphPad Prism or other analysis software.

## Setup

Python 3.10 or later. Tested with Python 3.12.16 and openpyxl 3.1.5. CSV input requires only Python's standard library. To read Excel workbooks directly:

```bash
python3 -m pip install -r requirements.txt
```

## Input format

Save organized OD600 time courses as CSV files (or Excel .xlsx workbooks) with elapsed time in minutes in column A, one column per culture, and one row per measurement. All sample headers follow this convention:

```text
Carbon_KSY1protein_KSY2RNA_r#
```

For example:

| Column header | Meaning |
|---|---|
| `Glu_KSY1SHARPRRM3_KSY2ABA_r2` | Glucose, SHARP RRM3–Sir2 fusion, ABA lncRNA, replicate 2 |
| `Gal_KSY1none_KSY2ABA_r1` | Galactose, empty KSY1, ABA lncRNA, replicate 1 |
| `Glu_KSY1SHARPRRM3_KSY2none_r1` | Glucose, SHARP RRM3–Sir2, empty KSY2, replicate 1 |
| `Gal_KSY1none_KSY2none_r1` | Galactose, neither component, replicate 1 |

Use exact, consistent, case-sensitive labels (no spaces, dashes or underscores inside protein and RNA labels). Use the lowercase label `none` for empty KSY1 or KSY2. Replicate numbers are positive integers.

An optional second row can record plate IDs (e.g., `P010`); leave its time cell empty. The scripts recognize this row automatically when sample plate metadata are present. Use `--plate-row yes` if the plate row is present but entirely blank, or `--plate-row no` if there is no plate row.

Blank OD600 cells represent missing measurements; do not enter arbitrary crossing times or substitute zeros for missing values. No-yeast columns labeled `Glu_noyeast_r1`, `Gal_noyeast_r1`, etc. are ignored; no blank subtraction or smoothing is performed. Time must increase strictly, with no missing time points in the time column.

The scripts accept multiple input files in one invocation, including all sheets of an Excel workbook. Duplicate sample identities are rejected rather than silently pooled. Organize each experiment or KSY1 vector version in a separate input set. Manually resolve repeated runs before analysis; sample labels alone are not evidence of biological pairing.

For the original full-screen workbooks, column A contains clock time and column B contains elapsed time in minutes. Add `--time-column 2` when reading those preserved workbooks. For standardized files and the focused RepA workbook, column A is elapsed minutes (default).

See [example_OD600.csv](examples/example_OD600.csv) for a small **simulated** dataset, with a header row, plate row, and one missing and one non-crossing curve. It is not manuscript data.

## Run the analysis

Run these commands from the repository directory. Use any output directory you like; the example below writes to `results/`.

```bash
python3 calculate_threshold_crossing.py examples/example_OD600.csv --out results
python3 calculate_growth_delay.py results/threshold_crossings.csv --out results
python3 calculate_interaction_contrast.py results/deltaT_summary.csv results/deltaT_replicates.csv --out results
python3 calculate_auc.py examples/example_OD600.csv --out results
```

The AUC calculation is independent of the threshold workflow and can be run on its own. Output directories are created automatically; an existing output file of the same name is overwritten. Keep results for different experiments in different directories.

### 1. Threshold-crossing times

`calculate_threshold_crossing.py`

For each complete curve, find the first upward crossing of threshold θ. Between consecutive measurements satisfying ODᵢ < θ ≤ ODᵢ₊₁, interpolate linearly:

```text
Tθ = tᵢ + (θ − ODᵢ) × (tᵢ₊₁ − tᵢ) / (ODᵢ₊₁ − ODᵢ)
```

If the curve is already at or above θ at its first measurement, the first measurement time is returned and flagged. Curves that never reach θ are not extrapolated. Entirely empty culture columns are marked missing; partially empty curves are marked incomplete and omitted from quantitative metrics. Non-crossing, missing and incomplete observations are distinct states. Blank numeric output cells indicate unavailable values, not zero.

Default thresholds: 0.2, 0.3, 0.4, 0.5, 0.6, 0.7 and 0.8. Override using, for example, `--thresholds 0.4 0.6`.

| Output | Contents |
|---|---|
| `threshold_crossings.csv` | Each culture × threshold, crossing time (min), crossing and curve status, plate, source, measurement count |
| `threshold_crossings_wide.csv` | Replicates side by side, grouped by strain, carbon source, threshold |
| `threshold_summary.csv` | Complete recorded curves, crossings, mean crossing time, sample SD, CV (%) within each strain and carbon source |
| `threshold_completeness.csv` | Counts and percentages reaching each threshold, separately for glucose and galactose; all strains, RBP-only (KSY2none), and RNA-only (KSY1none) controls |

Measurement completeness is calculated as crossings divided by complete recorded curves, excluding missing or incomplete curves from the denominator. Sample SD requires at least two crossing times. CV (%) = 100 × SD / mean, when defined.

### 2. Growth delay

`calculate_growth_delay.py`

The condition-level growth delay is the difference between the mean of available Gal crossing times and the mean of available Glu crossing times for the same KSY1/KSY2 strain:

```text
ΔTθ = mean(Tθ,Gal) − mean(Tθ,Glu)
```

By default, at least two valid crossings in each carbon source are required (`--min-crossings 2`). The means are conditional on crossing during the observation window; if either carbon source has too few crossings, ΔTθ remains blank. Positive ΔTθ denotes delayed growth in galactose.

Two replicate-level calculations are retained separately:

- `deltaT_matched`: Gal replicate r minus Glu replicate r (matched replicate labels, as used for the individual interaction contrasts in the focused RepA panel and top-hit panel).
- `deltaT_mean_glu`: Gal replicate r minus the mean of available Glu crossing times (used for some earlier carbon-source normalization analyses).

Neither is reported when the condition-level criterion is unmet. Matching replicate labels is not proof of paired cultures. The source plate IDs and plate agreement are recorded but are not used to fit a batch correction. With unequal or missing crossings, the matched mean can differ from ΔTθ computed from all available carbon-source means.

| Output | Contents |
|---|---|
| `deltaT_summary.csv` | Mean ΔTθ with crossing counts, carbon-specific mean/SD, status and matched-replicate summary |
| `deltaT_replicates.csv` | Both replicate-level growth-delay calculations and input crossing times, plate IDs and statuses |

### 3. Growth-delay interaction contrast

`calculate_interaction_contrast.py`

For synthetic lncRNA l and RBP-Sir2 fusion p, the additive expectation is ΔT(l,none) + ΔT(none,p) − ΔT(none,none). The interaction contrast is:

```text
Iθ = ΔT(l,p) − ΔT(l,none) − ΔT(none,p) + ΔT(none,none)
```

The three control terms are **condition-level means** calculated in step 2. Each pair and its three corresponding controls must have an evaluable ΔTθ; otherwise Iθ is non-evaluable. The default threshold is 0.4. Specify another calculated threshold with `--threshold`.

For individual replicates, subtract the same additive expectation from either replicate-level ΔT calculation in step 2. `I_matched` is the label-matched version used in the archived focused and top-hit analyses; `I_mean_glu` is provided separately. Positive Iθ indicates growth delay greater than the additive expectation and negative Iθ indicates less than expected. Growth remains an indirect functional readout, not proof of binding or specific URA3 silencing.

Default descriptive classification (`--cutoff 50`, min):

- Positive: Iθ > 50
- Near-zero: −50 ≤ Iθ ≤ 50
- Negative: Iθ < −50
- NE: cannot calculate Iθ

The cutoffs are descriptive, not statistical significance or equivalence criteria. By default all discovered nonempty RBP labels are included. To reproduce the 19-fusion combinatorial screen, explicitly exclude ELAVL1 and TARDBPRRM1 using `--exclude-rbp ELAVL1 TARDBPRRM1`. These fusions remain in the threshold and AUC data. Every architecture × retained RBP cell is included (non-evaluable when required measurements are absent). Matrices use alphabetical row and column order; reorder for figure presentation as needed.

| Output | Contents |
|---|---|
| `interaction_details.csv` | Mean ΔT terms, additive expectation, Iθ, category, status and replicate summary |
| `interaction_replicates.csv` | Per-replicate control-adjusted I values for both normalization conventions |
| `interaction_matrix.csv` | Numeric Iθ heatmap matrix |
| `interaction_category_matrix.csv` | Categorical matrix (positive, near_zero, negative, NE) |
| `interaction_status_matrix.csv` | Reasons a cell is non-evaluable |
| `interaction_counts.csv` | Category frequencies by lncRNA architecture |
| `top_positive_I_matched.csv`, `top_positive_I_mean_glu.csv` | Replicate values side by side for highest positive condition-level Iθ estimates (default 10; `--top` changes this number) |

The ranking uses the **condition-level** interaction, not matched-replicate means. An optional approximate SE in the detail table is the square root of the sum of sample variances divided by n across the eight crossing-time groups in the contrast. It assumes independent means, is conditional on observed crossings, and does not model plate effects or dependence due to shared controls. The sample SD of replicate I values does not include uncertainty in the fixed control means.

### 4. Cumulative growth (AUC)

`calculate_auc.py`

Integrate each complete raw OD600 time course over its full observed time interval by trapezoidal numerical integration:

```text
AUC = Σ [(ODᵢ + ODᵢ₊₁)/2] × (tᵢ₊₁ − tᵢ)
```

Units are OD600 × min. The final recorded time is used (the archived screen has measurements 0–2170 min). There is no smoothing, time normalization, endpoint extrapolation, or blank correction. The script rejects a collection of complete curves with unequal start/end times: harmonize experimental observation windows before comparing AUCs.

For a given strain:

```text
ΔAUC = mean(AUC_Gal) − mean(AUC_Glu)
ΔAUC_r = AUC_Gal,r − mean(AUC_Glu)
ΔΔAUC_r = ΔAUC_r − mean(ΔAUC_none,none)
```

Here the last reference is the carbon-source difference of the double-empty control (equivalently its mean Gal-replicate ΔAUC). A negative ΔΔAUC indicates lower cumulative growth in galactose relative to glucose than in the double-empty control. AUC contrasts are calculated when a mean is available from each necessary carbon source; sample counts are reported, and SD needs at least two values. Missing reference data leave the corresponding double-delta values blank. These AUC contrasts are not the four-condition growth-delay interaction contrast.

| Output | Contents |
|---|---|
| `AUC_replicates.csv` | AUC for every culture; measurement and status information |
| `AUC_summary.csv` | Carbon-specific AUC counts, means, sample SD, ΔAUC and ΔΔAUC |
| `AUC_contrast_replicates.csv` | Gal replicate AUC minus matched strain's mean Glu AUC, then minus double-empty ΔAUC |
| `AUC_wide.csv` | Glu and Gal replicate AUCs side by side |
| `deltaAUC_wide.csv` | Gal replicate ΔAUCs side by side |
| `double_deltaAUC_wide.csv` | Gal replicate ΔΔAUCs side by side |

For single-component control plots, select KSY2none rows (RBP-only) or KSY1none rows (RNA-only), including the common double-empty control. This yields the inputs for the supplementary AUC and threshold QC figures.

## Reproducing the combinatorial screen

If the organized full-screen Excel workbooks are extracted into `raw_data/`:

```bash
python3 calculate_threshold_crossing.py raw_data/KAH_KSY1All_KSY2*.xlsx --time-column 2 --out results/screen
python3 calculate_growth_delay.py results/screen/threshold_crossings.csv --out results/screen
python3 calculate_interaction_contrast.py results/screen/deltaT_summary.csv results/screen/deltaT_replicates.csv --threshold 0.4 --cutoff 50 --exclude-rbp ELAVL1 TARDBPRRM1 --out results/screen
python3 calculate_auc.py raw_data/KAH_KSY1All_KSY2*.xlsx --time-column 2 --out results/screen
```

The focused RepA workbook is analyzed separately with the same commands (first and fourth commands read the focused workbook with the default time column 1; omit the screen-specific exclusions in step 3). Do not combine different vector versions or experiments in the same invocation.

Figures were assembled in GraphPad Prism; these scripts regenerate the numerical tables, not the final figure styling. GFP time courses are outside this workflow.

## Verification

Run the self-contained tests (standard-library only):

```bash
python3 -m unittest discover -s tests -p 'test_*.py' -v
```

The `examples/expected_output/` directory contains the results generated from the simulated input. See [VALIDATION.md](VALIDATION.md) for numerical comparisons with archived experimental results and instructions to repeat these comparisons if the original files are available.

These are consolidated, portable implementations of the previously performed calculations; they are not represented as byte-for-byte copies of every exploratory script or chat-session code cell. Experimental raw data and archived manuscript data tables are not included in this code distribution.
