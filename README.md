# Shared daily processes in two group programs for chronic disease: analysis code

This repository contains the code behind the article *Shared Daily Processes in Contemplative and Cognitive-Behavioral Group Programs for Adults With Chronic Disease: A Secondary Analysis of a Randomized Trial*.

We share it so that anyone can see how each number was obtained, rerun the analysis and reuse the methods. The code goes from the raw daily export to every number, table value and data figure of the article and its supplement, and a verification script checks the reported numbers against the outputs.

## The study in brief

In a randomized trial, adults with chronic disease took part in one of two nine-week group programs: a contemplative, strength-based training (`CBWT`) or a cognitive-behavioral program (`CBT`). Every evening they rated six candidate processes and their well-being. We ask three questions:

| Question | Method | Scripts |
|---|---|---|
| 1. Do daily processes predict next-day well-being, and do these links differ between programs? | Multilevel models with random slopes | `11`, `12`, `14`, `15` |
| 2. How much do the links vary between people? | Person-specific regressions and meta-analysis | `13` |
| 3. Do daily experiences lead to one another differently in each program? | Multilevel networks and permutation tests | `21` to `25` |

An earlier version of the analysis used a two-day interval between process and outcome. The primary interval is now one day, and the two-day results are kept as a sensitivity analysis in `12` and `13`. The first commit of this repository holds the earlier version.

## What you need

- **R 4.5.1** with the packages and versions in `R_packages.txt`.
- **Python 3.12** with the packages in `requirements.txt`.

To install them:

```r
install.packages(c("dplyr", "tidyr", "readr", "lubridate", "lme4", "lmerTest", "MuMIn", "mlVAR",
                   "qgraph", "ecp", "metafor", "cluster", "simr", "ggplot2", "forcats", "stringr"))
```

```bash
pip install -r requirements.txt
```

## Data

The participant data are **not** part of this repository. The daily ratings come from people living with chronic disease, and the trial records contain personal and health information. The data are available from the corresponding author upon reasonable request.

`data/README.md` describes every file the code expects and its columns. Once you have them:

```
data/
├── raw/ema_master_completo.csv          daily EMA export (required)
└── private/
    ├── allocation.xlsx                  demographics (optional)
    ├── sample_conditions.csv            chronic-condition categories (optional)
    ├── attendance_ge4sessions.csv       session attendance (optional)
    └── code_aliases.csv                 IDs spelled differently across files (optional)
```

The `.gitignore` keeps everything in `data/raw/`, `data/private/` and `data/processed/` out of version control, as well as all generated tables, figures and logs. To add a second safeguard, run `bash tools/install_git_hook.sh` once. It installs a hook that refuses any commit containing data files.

## Running the analysis

From the repository root:

```bash
bash run_all.sh              # the whole analysis, in order
python3 verify/verify.py     # checks the reported numbers against the outputs
```

`run_all.sh` writes results to `tables/`, figures to `figures/` and one log per script to `logs/`. Every script can also be run on its own. Each one sets the random seed (20260519) at its start, so running a script alone gives the same result as running the whole pipeline.

Some steps take longer than the rest:

| Step | What it does | Time |
|---|---|---|
| `22_network_bootstrap.R` | 2 × 1,000 refits of the network model | about 7 h on one core |
| `24_network_permutation.R` | 2 × 1,000 refits of the network model | about 1 h on eleven cores |
| `33_gains_segment_length.R` | sudden gains with three segment lengths | about 15 min |

`N_CORES=8 bash run_all.sh` spreads the work over several cores, and `SKIP_LONG=1` skips these steps and reuses their outputs.

## What each script does

Every script opens with a short header that explains what it does and why, which files it reads and writes, and where its results appear.

| Script | Purpose | Reported in |
|---|---|---|
| `01_preprocess.R` | Builds the analytic dataset from the raw export | Method |
| `02_sample_descriptives.py` | Sample sizes, ratings, demographics, conditions | Method, Tables 1, S2 and S3 |
| `03_baseline_balance.R` | Baseline differences between programs | Results |
| `04_psychometrics.R` | Reliability of the daily items | Supplement S2 |
| `05_careless_responding.py` | Screening for careless answers | Supplement S3, Table S4 |
| `06_daily_change.R` | Change in daily ratings during the programs | Table 2 |
| `07_session_groups.R` | Session groups | Table S9 |
| `_lagged_functions.R` | Functions shared by scripts 06, 07 and 11 to 15 | |
| `11_lagged_multilevel.R` | Average links and differences between programs | Table 3 |
| `12_lagged_sensitivity.R` | The same models under 13 other choices, and in reverse | Tables S5 and S6 |
| `13_person_specific.R` | One coefficient per person, pooled, with condition as moderator | Tables 3, S7 and S8, Figure 2 |
| `14_power_simulation.R` | Differences that the design could detect | Method, Supplement S4 |
| `15_specificity.R` | Direct test of whether links are stronger for the processes that a program teaches | Results, Table S14 |
| `21_networks.R`, `22_network_bootstrap.R`, `23_network_summaries.R` | Networks, their stability and their indices | Figure 3, Tables S10 and S11 |
| `24_network_permutation.R` | Do the networks differ more than expected by chance? | Table S12 |
| `25_network_trend.R` | The networks without the improvement during the programs | Supplement S6 |
| `31_sudden_gains.R`, `32_gain_rates.R`, `33_gains_segment_length.R` | Sudden gains | Supplement S7, Table S13 |
| `51_figures.R`, `52_figure1_consort.py` | Figures | Figures 1 to 3 |

## Checking the results

`verify/expected_values.csv` lists the numbers as reported in the article, with the expression that recalculates each one. `python3 verify/verify.py` evaluates them all and should end with `0 failed`. Without the optional private files, the demographic checks are reported as SKIPPED.

## What the code does not produce

- **Formatted tables.** They contain the same values as the CSV files in `tables/`.
- **Registry counts.** The screening and allocation counts of Figure 1 come from the trial registry and are written in `52_figure1_consort.py`.
- **Randomization.** It was done before the study started.

## Names used in the data

| Name | Meaning |
|---|---|
| `CBWT` | Strength-based arm (Contemplative Practice-Based Well-Being Training) |
| `CBT` | Barrier-based arm (cognitive-behavioral therapy) |
| `baseline`, `intervention` | Study phases; the follow-up phase is excluded |
| `session_group` | Arm and weekday of the group sessions |
| `code` | Pseudonymous participant ID |

The raw export and the trial workbooks keep their original Spanish column names. Only `01_preprocess.R` and `02_sample_descriptives.py` read them, and both translate them straight away. In the raw data the arms are labeled `EBC` and `TCC`, the Spanish acronyms of the two programs.

## Reusing this code

The code is released under the MIT license (`LICENSE`), so you may reuse and adapt it with attribution. If it helps your work, please cite the article. `session_info.txt` records the R session used for the published results.

Questions and suggestions are welcome through the issue tracker of this repository.
