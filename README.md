# 202612_lsd-analogs-in-vitro-kinetics

Python code for time-course analysis and kinetic modeling of in vitro metabolites of N-1-acylated LSD analogs
(peak-area extraction from LC–QTOF/MS reports, first-order parent depletion, modified Bateman model for metabolites,
scaled intrinsic clearance, and rate-constant comparison among analogs).

Associated publication: under review. The reference will be added here when the article is published.

The repository name starts with the year and month of the study (YYYYMM); later studies are archived in separate repositories.
Each release (tag) of this repository pins the code of this study. The version DOI of each release is issued by Zenodo; the concept DOI always points to the latest release.

| Release | Study | DOI |
|---|---|---|
| v1.0.0 | Four N-1-acylated LSD analogs (human liver microsomes) | [10.5281/zenodo.25218847](https://doi.org/10.5281/zenodo.25218847) |
| v1.0.1 | Same code as v1.0.0; citation metadata (author) corrected | [10.5281/zenodo.25219273](https://doi.org/10.5281/zenodo.25219273) |

## Workflow

The three scripts in `scripts/` are run in this order. Each has a configuration section at the top (compound names, m/z lists,
thresholds, paths). **The values in the archived scripts are dummy examples**; replace them with those of your own study.

| Step | Script | Input | Output |
|---|---|---|---|
| 1 | `extract_peaks_and_plot_time_course.py` | `data/*.xls` (MassHunter reports) | `data/processed_data/<compound>_processed.csv` (peak areas) and `results/Fig.2.tiff` (time-course figure) |
| 2 | `n1_acyl_lsd_kinetics_clearance.py` | `data/processed_data/*_processed.csv` | `results/fitting_results.csv`, `results/kinetics_and_clearance_summary.csv`, fit figures in `results/figures_fit/` |
| 3 | `plot_kinetics_interactions_and_rates.py` | `results/fitting_results.csv` | `results/Fig4.tiff` (rate-constant comparison) and `results/Fig5.tiff` (metabolic stability map) |

**Run the scripts from the repository root.** All paths are relative to the working directory, so that `data/` and `results/` are found. Result tables and figures are written to `results/`.

Step 1 processes one compound per run: set `COMPOUND_NAME` (and `FILEPATHS`, `PARENT_MZ`, `PARENT_RT`, `TARGET_MZ_LIST`) for a compound, run the script, and repeat for each compound. Run Step 2 after the `*_processed.csv` files of all compounds have been written.

**Use exactly the same compound name in all three scripts.** The name is matched as a string: `COMPOUND_NAME` in Step 1 (it becomes the file name `<name>_processed.csv`); the keys of `COMPOUND_SETTINGS`, `COMPOUNDS`, `PARENT_SEARCH_RANGE`, and `EXCLUDE_RT_MZ_CONFIG` in Step 2; and `TARGET_COMPOUNDS`, `ALKYL_COMPOUNDS`, and `TMS_COMPOUNDS` in Step 3. If the names differ, Step 2 skips the compound (and stops with an error if no compound matches). In Step 3, Figure 4 includes only the compounds listed in `TARGET_COMPOUNDS`, and a compound missing from `ALKYL_COMPOUNDS` or `TMS_COMPOUNDS` is classified without warning as aromatic or non-TMS; Figure 5 shows every compound in `fitting_results.csv`.

## Outputs

All outputs are written to `results/` (and `data/processed_data/` for Step 1).

**`data/processed_data/<compound>_processed.csv`** (Step 1): one row per detected peak; columns `label`, `mz`, `RT`, `time`, `Area`, `n`, `date` (see Data).

**`results/fitting_results.csv`** (Step 2): one row per fitted analyte (the parent compound and each metabolite).

| Column | Content |
|---|---|
| `compound` | parent compound |
| `shift_type` | `Parent`, or the metabolic pathway (`Deethylation`, `Dehydrogenation`, `Monohydroxylation`, `Deacylation(LSD)`), assigned from the m/z shift defined in `MZ_SHIFTS` |
| `label` | feature label (m/z and retention time); distinguishes isomers within a pathway |
| `kf`, `kf_se` | apparent formation rate constant (min⁻¹) and its standard error (for the parent: `kf` = 0, `kf_se` empty) |
| `ke`, `ke_se` | elimination rate constant (min⁻¹) and its standard error; for the parent, `ke` is `kp` |
| `nRMSE`, `pseudo_R2` | goodness of fit of the metabolite model (placeholders for the parent) |
| `r2_adj` | adjusted R² of the parent regression (empty for metabolites) |
| `fit_range` | time window (min) of the parent regression, written as a tuple (with NumPy 2 it appears as `(np.float64(2.5), np.float64(16.0))`; the summary table shows it as `2.5-16.0 min`); `Whole` for metabolites |
| `A0` | initial peak area of the parent, also used for the metabolite models |

**`results/kinetics_and_clearance_summary.csv`** (Step 2): the same results formatted as a publication table (`Parent Compound`, `Analyte`, `Initial Area (A0)`, `kf (min-1) ± SE`, `ke (min-1) ± SE`, `nRMSE`, `pseudo-R2`, `adj-R2(P)`, `Fit Range`), plus the following columns, which are filled for the parent rows only (`-` otherwise):

| Column | Content |
|---|---|
| `half_life`, `half_life_se` | in vitro half-life `ln 2 / kp` (min) and its standard error |
| `CL_int`, `CL_int_se` | scaled intrinsic clearance (mL/min/kg) and its standard error |

The summary table has no `label` column; rows of the same pathway (isomers) appear in the same order as in `fitting_results.csv`. A value that is zero or undefined is shown as `-`.

The half-lives and clearances are also printed to the console.

**Figures**

- `results/figures_fit/<compound>_all_1.tiff` (Step 2): time course of one compound on a logarithmic peak-area axis. Filled markers are the mean ± SD of the replicates; open markers are the replicates removed as outliers; dashed lines are the fitted parent decay and metabolite curves. Colors indicate the pathway.
- `results/Fig.2.tiff` (Step 1): one panel per target m/z (parent first), showing the mean peak area ± SD versus incubation time for every peak detected at that m/z. The detected non-parent peaks are numbered in ascending order of m/z and then retention time: `NSBxx` for metabolites without the acyl group (these take the first numbers) and `SBxx` for metabolites that retain it (`xx` is a serial number). The label pool is defined by `remaining_names` in the script; adjust it to the number of peaks detected in your study.
- `results/Fig4.tiff` (Step 3): panels (a)–(e) compare the compounds by structure (alkyl or aromatic acyl group) and TMS substitution (absent or present): (a) elimination rate of the parent, (b)–(e) apparent formation rate of each pathway (summed over isomers, except for monohydroxylation, where each isomer is plotted). Values below `KF_CUTOFF` are drawn faintly.
- `results/Fig5.tiff` (Step 3): each metabolite is plotted by `kf` (x axis, log scale) versus `ke/kp` (y axis, log scale). The dashed line marks `ke = kp`. Marker shape indicates the compound; color and hatching indicate the pathway. Metabolites with `kf` below `KF_CUTOFF` are drawn faintly and without error bars.

## Methods implemented (summary)

- Parent compound: log-linear regression of peak area versus time; the fitting window with the maximum adjusted R² gives the elimination rate constant `kp` and the initial area `A0`.
- In vitro half-life `t1/2 = ln 2 / kp` and scaled intrinsic clearance `CLint` (liver weight 20 g/kg, microsomal protein 45 mg/g liver, protein concentration 0.5 mg/mL).
- Metabolites: modified Bateman model for consecutive first-order processes, with `kp` and `A0` taken from the parent fit; formation (`kf`) and elimination (`ke`) rate constants are fitted with `scipy.optimize.curve_fit`.
- Metabolites whose peak area is highest at the first time point and decreases thereafter: `ke` is fixed so that the modeled peak time equals that time point, and only `kf` is fitted. No standard error is given for these `ke` values (`ke_se` = 0 in `fitting_results.csv`; shown without "±" in the summary table).
- Deacylation product (LSD): identified by the fixed m/z 324.2070 (LSD, [M+H]+), which is independent of the analog.
- Standard errors of `ke/kp` (Figure 5) are propagated by the delta method, assuming no covariance between `ke` and `kp`.
- In the summary table, the `nRMSE` and `pseudo-R2` entries of the parent compound are placeholders (0 and 1); the fit of the parent is evaluated by `adj-R2(P)`.
- Replicate outliers: modified Z-score based on the median absolute deviation (threshold 3.5); it is applied only to groups with four or more replicates.
- Peaks below the area threshold (100,000) are excluded. Step 1 also discards peaks with a retention time at or above `RT_MAX`.
- Analysis range (Step 2): only data with 0 < time ≤ `FIT_TIME_MAX` are used for fitting (the parent regression window is further restricted by `PARENT_SEARCH_RANGE`); the plots extend to `PLOT_TIME_MAX`. Features with fewer than two data points, and metabolites with fewer than three time points, are not analyzed.

Metabolite rate constants are derived from peak areas under the assumption of equivalent MS response and are intended for relative comparison, not absolute quantification.

## Data

No experimental data and no study-specific m/z lists are included in this release (the configuration sections contain dummy values).
The input and output locations are set in the configuration section of each script; the default layout is:

- Step 1 reads MassHunter `.xls` reports from `data/` and writes `data/processed_data/<compound>_processed.csv` and `results/Fig.2.tiff`. The Japanese-locale report layout is assumed (see the `delimiter` line in `extract_peak_table()` for English-locale reports).
- Step 2 reads those CSV files. Required columns:

  | Column | Content |
  |---|---|
  | `label` | feature label, `mz<m/z>_RT<retention time>min` (text) |
  | `mz` | target m/z (number) |
  | `RT` | retention time of the peak (min) |
  | `time` | incubation time (min) |
  | `Area` | peak area as reported by MassHunter (arbitrary units) |
  | `compound` | compound name (optional; if absent, the part of the file name before `_processed.csv` is used) |

  Step 1 also writes the columns `n` (replicate number) and `date`; Step 2 does not use them.
- Step 1 reads the incubation time, replicate number, and date from the sample name stored in cell M2 of each report (row 2, column 13 of the sheet; `iloc[0, 12]` in pandas, which treats the first sheet row as the header). The name must follow `<prefix>_HLM<time>min<replicate>-...-<YYMMDD>`, for example `LSD_HLM5min1-1uL-251113` (5 min, replicate 1, 13 November 2025). If a part is missing, the corresponding value becomes empty and the file cannot be used.
- The parent peak is identified in Step 1 by an exact match of `PARENT_MZ` and the retention time in the label (rounded to 0.1 min). Give `PARENT_RT` with one decimal place.
- Step 1 keeps only features that have at least five replicates at two or more incubation times.

**Availability.** The study-specific settings (target m/z lists) and the processed peak-area data of this study will be added to this archive when the study is published.
Until then, they are available from the corresponding author on reasonable request.

## Requirements and setup

Python 3.14.6 and SciPy 1.18.0 were used for the archived results; see `requirements.txt` for the packages (Python 3.10 or later is required).
Reading `.xls` reports requires `xlrd`.

```
python -m venv .venv
.venv\Scripts\activate        # Windows (macOS/Linux: source .venv/bin/activate)
pip install -r requirements.txt
```

## Reuse for a new study

1. Put your input data under `data/` and edit the configuration section of each script (compound names, parent m/z, target m/z list, thresholds, paths). Run from the repository root.
2. Run the three scripts in order.
3. Create a new release; Zenodo then issues a new version DOI.

## License

MIT (see `LICENSE`).

## Disclaimer

This software is provided for research and analytical purposes only. The authors make no warranty as to the accuracy of the calculated values, their suitability for regulatory or legal judgment, or their use for predicting in vivo pharmacokinetics or effects, and accept no liability for any damage or dispute arising from its use. The code processes analytical data only; compliance with the laws and institutional rules on controlled substances is the responsibility of the user.
MassHunter is a product of Agilent Technologies; NumPy, pandas, SciPy, Matplotlib, and xlrd belong to their respective owners and are not redistributed in this repository.

## Citation

See `CITATION.cff` and the version DOI of the release you used.
