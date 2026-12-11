# Bangladesh WHO STEPS: within-visit blood pressure variability

R analysis code accompanying the study **Within-Visit Blood Pressure Variability and Protocol-Dependent Hypertension Screening Classification in the Bangladesh WHO STEPS 2009–2010 Survey Sample**.

**Publication:** *International Journal of Hypertension* (2026). [Article and citation](https://doi.org/10.1155/ijhy/7983924).

**Research contact:** Md Abdullah Al Mamun (published as Mohammed A. Mamun).

## Overview

The study examines how sequential blood pressure measurements and alternative measurement protocols influence raised blood pressure classification within the same visit. The primary comparison is the first reading versus the average of readings two and three, using a common complete-BP sample. The threshold is systolic BP ≥140 mmHg or diastolic BP ≥90 mmHg. The reference protocol is not a diagnostic gold standard. Participant-level sampling weights were unavailable; the analysis uses equal weights and retains stratification and PSU clustering for design-based uncertainty estimation. Reported percentages describe the analytic sample rather than weighted national prevalence.

The analysis covers data preparation and quality control, descriptive statistics, sequential and paired comparisons, protocol-dependent classification, agreement and repeatability, Bland–Altman analysis, threshold-proximity spline models, modified Poisson regression, sensitivity analyses, supplementary heart rate analyses and publication figures.

## Repository files

| File | Purpose |
|---|---|
| `analysis.R` | Full analysis pipeline, based on final v6.1, with publication-ready figure exports |
| `check_results.R` | Optional check of selected published headline counts and percentages |
| `../.gitignore` | Repository-wide exclusions for local data, generated outputs and R session files |

## Data access and confidentiality

The participant-level WHO STEPS dataset is **not included**. Obtain the Bangladesh WHO STEPS 2009–2010 dataset through the appropriate WHO data-access procedure, subject to its applicable conditions. The script expects the original variable names (converted to lowercase during import) and coding used in the study, with either CSV or SPSS SAV input.

Use this code only with data you are authorised to access. Do not commit raw data, participant-level QC extracts, generated output files or other restricted material. The Bland–Altman figure contains individual measurement pairs. A record-level QC export is disabled by default and can be enabled for authorised local use only. Review any files before sharing them; `.gitignore` does not protect files that are already tracked or custom output locations.

## Requirements

- R 4.1 or later (native pipe syntax is used); a recent R installation is recommended.
- CRAN packages: `data.table`, `dplyr`, `tidyr`, `survey`, `ggplot2`, `haven`, `irr`. The script also uses `splines`, supplied with R. Use `ggplot2` 3.4.0 or later for the `linewidth` argument.

Install dependencies in R if necessary:

```r
install.packages(c("data.table", "dplyr", "tidyr", "survey", "ggplot2", "haven", "irr"))
```

The author’s local validation run used R 4.5.2 on macOS (Apple silicon), with the following direct package versions:

| Package | Version |
|---|---|
| data.table | 1.18.2.1 |
| dplyr | 1.2.1 |
| tidyr | 1.3.2 |
| survey | 4.5 |
| ggplot2 | 4.0.1 |
| haven | 2.5.5 |
| irr | 0.85 |
| splines | Included with R 4.5.2 |

The pipeline records `sessionInfo()` on each completed run. The package versions above describe the validation environment; they are not a dependency lockfile.

## Running the analysis

1. Obtain the authorised original dataset. Place `bgd2009.csv` (or `bgd2009.sav`) in this manuscript directory locally. Both names are excluded from version control. Alternatively, keep it outside the repository and set `STEPS_DATA_FILE` to its path.
2. Start R in this manuscript directory with a clean session and install the dependencies above.
3. Run the complete pipeline:

```sh
Rscript analysis.R
```

Alternatively, in R or RStudio:

```r
Sys.setenv(STEPS_DATA_FILE = "path/to/bgd2009.csv")
source("analysis.R")
```

By default, results are written to `outputs/`. To use a different location, set `STEPS_OUTPUT_DIR` before running. Choose a private location for all outputs. For authorised local record-level QC only, set `STEPS_EXPORT_RECORD_QC` to `true`.

### Input variables

The import checks the following core fields: `stratum`, `psu`, `sex`, `age`, `m11a`, `m11b`, `m12a`, `m12b`, `m13a`, `m13b`, `m14`, `m16a`, `m16b`, `m16c`.

The source also uses `pid`, `m3`, `m4`, `m5`, `m7`, `m8`, `m9`, `m10`, `t1` and `t9`. These are accepted as optional at import, but the full adjusted models require sufficient nonmissing anthropometric, pregnancy, tobacco-use and cuff-size information. A dataset lacking those fields may not support the complete analysis. See the variable construction section of `analysis.R` for exact coding and cleaning rules. No new imputation or recoding is introduced for this release.

## Outputs

The script writes numbered CSV tables, quality-control summaries, model coefficients and joint tests, sensitivity results, a main analysis summary, and software session information. It also exports the following figures as vector PDF and corresponding 300 dpi PNG files:

| Publication figure | PDF | Legacy PNG filename |
|---|---|---|
| Figure 1: Sequential BP readings | `Figure_1.pdf` | `Figure_1_BP_Sequential_Readings.png` |
| Figure 2: Raised BP by protocol | `Figure_2.pdf` | `Figure_3_Classification_By_Protocol.png` |
| Figure 3: Threshold proximity | `Figure_3.pdf` | `Figure_4_Threshold_Proximity.png` |
| Supplementary Figure S1: Bland–Altman | `Supplementary_Figure_S1.pdf` | `Figure_2_Bland_Altman.png` |

The historical PNG names are retained for compatibility with the original manuscript assembly workflow. The Word assembly script is not included.

## Checking the results

After running the analysis on the original data, run:

```sh
Rscript check_results.R
```

The check compares the common analytic sample size, first-reading classification percentage, mean-readings-2–3 classification percentage and conditional downward reclassification percentage with the published headline results (9,275; 21.01%; 17.30%; 22.11%, respectively). This is a limited check, not a substitute for comparing all tables and figures with the article and supplementary material. If `STEPS_OUTPUT_DIR` was customised, set it to the same location before running the check.

## Release provenance and validation status

This repository is prepared from the supplied **version 6.1 final analysis** and the supplied final publication figure-generation section. Statistical calculations, outcome definitions, model specifications, spline construction and sensitivity analyses have been retained. Changes are limited to documentation, configurable local paths, opt-in record-level QC export and integration of the title-free publication figure exports. Original and supplementary output naming conventions are retained, apart from the default output directory.

The author completed a local run of the cleaned pipeline on the original dataset. The resulting output archive was inspected and the selected headline values agreed with the study: the common sample was 9,275, raised BP at Reading 1 was 21.01% (1,949 participants), raised BP using mean Readings 2–3 was 17.30% (1,605 participants), and conditional downward reclassification was 22.11% (431 of 1,949). The public-release script differs from the locally run version only in comments; executable lines are unchanged. This is not independent replication or a full comparison of every output against the original v6.1 output archive.

## Citation and reuse

Please cite the associated [published article](https://doi.org/10.1155/ijhy/7983924) when referring to this analysis. No software licence is specified. Public visibility does not by itself grant a general licence to reuse or redistribute the code. The dataset is governed separately by its own access conditions.
