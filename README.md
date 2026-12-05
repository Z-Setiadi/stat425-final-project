# STAT 425 Final Project: Bayesian Analysis of AI-Suggestion Adoption

This project analyzes whether participants adopt AI chess suggestions over time and whether adoption changes with the AI's previous reliability and previous-task feedback.

## Research question

> How does adoption of AI suggestions change over time based on the previous performance of the AI?

The experimental files contain 50 participants in two conditions:

- **Condition 1:** AI accuracy changes from 80% to 20% after the first 20 main puzzles.
- **Condition 2:** AI accuracy changes from 20% to 80% after the first 20 main puzzles.

Each participant file contains three practice puzzles followed by 30 main puzzles.

## Project structure

- `Data/` — raw participant CSV files and generated cleaned/summary CSV files.
- `Figures/` — generated exploratory, descriptive, and Bayesian PNG figures.
- `Results/` — generated Bayesian summary and model CSV files.
- `data-cleaning.r` — merges the participant-condition files and derives analysis variables.
- `descriptives.r` — creates sample, confidence, reliability, and adoption descriptives.
- `eda.r` — creates overall, over-time, and prior-performance exploratory plots.
- `bayesian-analysis.r` — fits Bayesian multilevel logistic regression models and performs posterior predictive, held-out, and sensitivity analyses.

## Requirements

Use R 4.x from the project root. The following R packages are used:

- Required for cleaning, descriptive analysis, and EDA: `ggplot2`
- Required for the Bayesian analysis: `MASS`, `ggplot2`, `patchwork`
- Optional for an additional `brms` cross-check: `brms`
- Optional on macOS for font-aware figure rendering: `ragg`, `systemfonts`

Install the core packages with:

```r
install.packages(c("ggplot2", "patchwork", "MASS"))
```

For the optional `brms` cross-check:

```r
install.packages("brms")
```

Times New Roman is configured for 12-point descriptive and EDA figure text. If Times New Roman is unavailable, update the `family` settings in `descriptives.r` and `eda.r` to an installed serif font.

## Reproducing the analysis

Run every command from the project root, the directory containing `Data/`.

### 1. Clean and combine the raw data

```bash
Rscript data-cleaning.r
```

This reads `Data/data#_#.csv`, excludes practice and score-summary rows where needed, and writes:

- `Data/cleaned_decisions.csv`
- `Data/accuracy_summary.csv`
- `Data/adoption_summary.csv`

It produces 3,300 cleaned decision rows: 50 participants × 2 conditions × 33 decision rows.

### 2. Generate descriptive statistics and plots

```bash
Rscript descriptives.r
```

This creates summary CSV files in `Data/` and descriptive PNG files in `Figures/`.

### 3. Generate exploratory data-analysis plots

```bash
Rscript eda.r
```

This creates overall adoption, adoption over time, and prior-AI-accuracy plots in `Figures/`.

### 4. Run the Bayesian analysis

```bash
Rscript bayesian-analysis.r
```

The Bayesian script writes models, diagnostics, posterior summaries, prediction summaries, and held-out comparisons to `Results/`, and PNG figures to `Figures/`.

If `brms` is not installed, open `bayesian-analysis.r` and set:

```r
RUN_BRMS_CHECK <- FALSE
```

The main custom MCMC analysis does not require `brms`. Runtime is approximately 5–10 minutes, depending on the machine.

## Derived variables

| Variable | Description |
|---|---|
| `participant_id` | Participant number parsed from the filename. |
| `condition` | Experimental condition: `1` is high-to-low AI accuracy; `2` is low-to-high. |
| `trial_index` | Decision order within a participant-condition file, from 1 to 33. |
| `practice` | `TRUE` for the first three practice decisions; `FALSE` for the 30 main-task decisions. |
| `main_trial` | Main-task trial number, from 1 to 30. Practice trials are `NA`. |
| `accuracy_phase` | Scheduled AI accuracy phase: `practice`, `high`, or `low`. |
| `assigned_ai_accuracy` | Scheduled AI accuracy: `0.8` in high phases or `0.2` in low phases. |
| `adopted` | `1` if `bmove2` matches `aisugg`; otherwise `0`. |
| `ai_correct` | `1` if `multiPV` is `1`; `0` if `multiPV` is `7`. |
| `prior_ai_correct` | AI correctness on the immediately preceding decision within the participant-condition sequence. |
| `prior_ai_accuracy` | Cumulative proportion of earlier decisions in which the AI was correct. |

The first row in each participant-condition sequence has no lagged prior-performance value. Lagged variables use only earlier decisions and do not mix information across conditions or participants.

## Variable definitions

- `bmove1` — participant's unaided first move.
- `aisugg` — AI-suggested move.
- `bmove2` — participant's final move after seeing the AI suggestion.
- `feedback1` — feedback on the participant's unaided move.
- `feedback2` — feedback on the participant's final move.
- `multiPV` — AI rank: `1` denotes the best move and `7` denotes the intentionally poor move.
- `selfconf` — participant's reported self-confidence, normalized to 0, 0.25, 0.50, 0.75, or 1.
- `aiconf` — participant's reported confidence in the AI, on the same scale.

## Output folders

- `Figures/` contains all PNG plots.
- `Results/` contains all Bayesian model summaries and diagnostics.
- `Data/` contains cleaned data and small descriptive/summary CSV files.

## Full reproducible workflow

```bash
Rscript data-cleaning.r
Rscript descriptives.r
Rscript eda.r
Rscript bayesian-analysis.r
```

From an R console, the scripts can instead be run with:

```r
source("data-cleaning.r")
source("descriptives.r")
source("eda.r")
source("bayesian-analysis.r")
```

All scripts should be run from the project root so relative paths resolve correctly.

## Data Attribution

The dataset used in this project was originally published by Chong et al. (2022) and obtained from [Mendeley Data](https://doi.org/10.17632/ng33vg479n.1). The dataset is licensed under the [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) license.

The original dataset was modified for this project through data cleaning and the creation of derived variables. These modifications are documented in the accompanying code.
