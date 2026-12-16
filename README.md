# Residual vs. Difference Score Reliability: Monte Carlo Simulation Code

Code and result tables for the paper

> Wang, C.-C. (in press). Why does regression rarely help? Reliability boundaries in the composite face task. *Attention, Perception, & Psychophysics*. *[Add year and DOI once assigned.]*

The study compares the reliability of residual scores (ρres, also written ρ(U)) with that of difference scores (ρdif, also written ρ(D)).

| | What it does | Where | Needs external data? |
|---|---|---|---|
| **Experiment 1** | Grid-search Monte Carlo simulation over component reliabilities, variances and inter-condition correlations | `experiment1/` | No (all data are simulated) |
| **Experiment 2** | Simulation parameterized by the empirical data of Jin et al. (2024; N = 480), Modes 1–6 | `experiment2/` | Yes (OSF download, see Section 3) |

## 1. Requirements

Python 3.9 or later.

```bash
pip install -r requirements.txt     # numpy, pandas
```

Experiment 1 uses `numpy` and `pandas`; Experiment 2 uses `numpy` only. The code was last tested with Python 3.13, numpy 2.5 and pandas 3.0.

## 2. Repository layout

```
README.md
LICENSE
requirements.txt
experiment1/
  run_experiment1.py                  # one-command driver for Steps 1-6
  step1_simulation.py                 # Step 1: simulation (main grid)
  step1_simulation_equal_variance.py  # Step 1 variant: component variances constrained equal
  step2_merge_batches.py              # Step 2: merge batch files
  step3_P_rhoRes_gt_rhoDif.py         # Step 3: P(rho_res > rho_dif)        -> Table 3
  step4_mean_difference.py            # Step 4: mean(rho_res - rho_dif)     -> Table 4
  step5_P_rhoRes_ge_threshold.py      # Step 5: P(rho_res >= .70)
  step6_P_rhoDif_ge_threshold.py      # Step 6: P(rho_dif >= .70)
  step7_P_by_rho_x1x2.py              # Step 7: P(rho_res > rho_dif) by rho(x1), rho(x2), rho_x1x2 -> Supplementary Table 7
experiment2/
  Experiment2_pipeline_en.py          # Experiment 2: full pipeline (Tables 5 and 6)
results/
  experiment1/N100/, N5000/, equal_variance_N100/   # result tables from earlier runs
  experiment2/N50_reproduced/, N5000_reproduced/    # outputs of experiment2 script (see Section 4)
```

> **Note on result-file names.** The output files written by Steps 3–6 carry older labels (`...Table2...`, `...Table4...`) from an earlier draft. They do not match the table numbers in the manuscript. The mapping is: Step 3 → Table 3, Step 4 → Table 4. Steps 5 and 6 (probability of reaching .70) are not shown as numbered tables in the main text; their full 729-cell results are provided for readers who want them.

### Raw replication-level data (N = 50)

The complete raw Monte Carlo output of the published N = 50 run (all replication-level results, the contents of `multivariate_simulation_merged/`) is archived in the release **v1.0.0** ("Raw simulation data and raw data for N50", file `raw.data.for.N50.rar`) of this repository. These are the data from which Tables 3 and 4 of the manuscript were computed with Steps 3 and 4.

### Relabeling of earlier files and tables

The earlier version of this repository (see the release `v1-original-submission`, which keeps every original file) used file names and table labels from an earlier draft of the manuscript. The table numbers in the final manuscript differ, so the files were renamed and the tables relabeled as follows.

| Earlier file name (release `v1-original-submission`) | Current file | Table in the final manuscript |
|---|---|---|
| `Step1_Monte_Carlo_Simulation_20251126` (`Monte_Carlo_Simulation_20251121.py`) | `experiment1/step1_simulation.py` | simulation for Tables 3 and 4 |
| `Step2_Monte_Carlo_Simulation_20251126` | `experiment1/step2_merge_batches.py` | (merge step) |
| `Step3_Table2_20251126` (`Monte_Carlo_Simulation_table2_20251121.py`) | `experiment1/step3_P_rhoRes_gt_rhoDif.py` | **Table 3** (earlier labeled Table 2) |
| `Step4_Table3_20251126` (`Monte_Carlo_Simulation_table3_20251121.py`) | `experiment1/step4_mean_difference.py` | **Table 4** (earlier labeled Table 3) |
| `Step5_Table4_rhoU_20251126` | `experiment1/step5_P_rhoRes_ge_threshold.py` | not a numbered table in the main text (earlier labeled Table 4) |
| `Step6_Table5_rhoD_20251126` | `experiment1/step6_P_rhoDif_ge_threshold.py` | not a numbered table in the main text (earlier labeled Table 5) |
| `Experiment1equalvariancecode20260611.py` | `experiment1/step1_simulation_equal_variance.py` | Supplementary Tables 1-7 |
| `Add simulation script for Table 5 and Table 6 (Modes 1-6).py` | `experiment2/Experiment2_pipeline_en.py` | Tables 5 and 6; Supplementary Tables 9 and 10 |
| (new) | `experiment1/step7_P_by_rho_x1x2.py` | Supplementary Table 7 |
| (new) | `experiment1/run_experiment1.py` | runs Steps 1-6 in one command |

In the earlier files, the symbols ρ(U) and ρ(D) denote the residual-score reliability (ρres) and the difference-score reliability (ρdif) of the manuscript. Result files from earlier runs keep their original names; their contents correspond to the manuscript tables as listed above.

## 3. Experiment 2 input data

Experiment 2 uses the open-access trial-level data of Jin et al. (2024), `data_2faces_correlation.csv`, hosted on OSF: <https://osf.io/pnrwk/>. The data are **not** copied into this repository. Download the file and place it in your working directory (or pass its path with `--csv`).

Columns used by the code: `Subject`, `Task` (`CCF` / `SCF`), `Alignment` (`ali` / `mis` / `iso`), `Congruency` (`con` / `inc`), `SD` (`same` / `diff`), `StimGroup`, `Correct`, `RT`. (The file has 337,920 trials from 480 participants.) The analysis uses the complete, untrimmed data.

## 4. How to verify the results

### Experiment 2 (about 10 seconds)

```bash
cd experiment2
python Experiment2_pipeline_en.py --csv /path/to/data_2faces_correlation.csv
```

Defaults: `--n_subj 50 --n_iter 1000 --seed 2026`, trial split by `StimGroup`. The seed is fixed, so the output is reproducible. The three CSV files written to the working directory are:

| File | Content |
|---|---|
| `Complete_Table5_N480_<timestamp>.csv` | Descriptive statistics (M, SD, CV, skewness, excess kurtosis) per score → **Table 5** |
| `Complete_Table5_Needed_r_<timestamp>.csv` | Correlations between the paired conditions used as simulation inputs |
| `Complete_Table6_MC_Skewed_N50_<timestamp>.csv` | Modes 1–6: ρdif, ρres, gain, % ρres > ρdif → **Table 6** |

Expected values in the `StimGroup` rows of the Table 6 file (N = 50):

| Mode | Mρdif | Mρres | Gain | ρres > ρdif |
|---|---|---|---|---|
| 1 (CCF d′) | .3434 | .4961 | .1527 | 97.59% |
| 2 (CCF raw RT) | .3940 | .2541 | −.1399 | 11.31% |
| 3 (CCF log RT) | .2448 | .3226 | .0779 | 81.55% |
| 4 (SCF accuracy, same trials) | .5410 | .5792 | .0382 | 84.14% |
| 5 (SCF raw RT, same trials) | .2696 | .2899 | .0202 | 77.36% |
| 6 (SCF log RT, same trials) | .2321 | .2467 | .0146 | 86.40% |

Reference outputs are in `results/experiment2/N50_reproduced/`. For N = 5,000 (Supplementary Table 9) run with `--n_subj 5000` (about 20 seconds); Modes 1, 4, 5, 6 give ρres > ρdif in 100% of valid iterations, Mode 2 gives 0%, and Mode 3 has no valid iteration (reference: `results/experiment2/N5000_reproduced/`).

Further options: `--splits` (default `StimGroup,OddEven`), `--calibrate` (not used in the paper).

**Modes.**

| Mode | Design | Measure | Effect (X1 − X2) |
|---|---|---|---|
| 1 | Complete (CCF) | d′ | congruent − incongruent, within aligned and within misaligned trials, then combined across alignment |
| 2 | Complete (CCF) | raw RT | incongruent − congruent, then combined across alignment |
| 3 | Complete (CCF) | log RT | incongruent − congruent, then combined across alignment |
| 4 | Standard (SCF), same trials only | accuracy | misaligned − aligned |
| 5 | Standard (SCF), same trials only | raw RT | aligned − misaligned |
| 6 | Standard (SCF), same trials only | log RT | aligned − misaligned |

Scoring: D = X1 − X2; residual score Xres = X1 − (β0 + β1·X2), with X1 the primary and X2 the control condition. Steps inside the pipeline: (1) per-participant scores from trial data; (2) first stage, Guttman's λ2 per condition from a participant × stimulus-group (or odd/even) matrix; (3) data generation reproducing the empirical means, covariances and skewness; (4) second stage, ρdif and ρres per simulated sample, keeping only samples that satisfy CTT admissibility (|r| ≤ √(rxx·ryy)). In the Table 6 output, `Status = Relaxed_Empirical_Exception` marks runs where the empirical correlation exceeds this limit (Modes 3 and 5 here); these runs are still simulated.

### Experiment 1

**One command** (runs Steps 1–6 in a new output folder):

```bash
cd experiment1
python run_experiment1.py --n_subj 50 --n_iter 1000 --outdir run_N50
```

| Option | Default | Meaning |
|---|---|---|
| `--n_subj` | 50 | Sample size N per draw (the paper reports 50, 100, 5,000) |
| `--n_iter` | 1000 | Iterations per parameter combination |
| `--variant` | `unequal` | `equal` = component variances constrained to be equal (Supplementary Tables 1–7) |
| `--seed` | none | Optional random seed. The published runs were **not** seeded, so exact values differ from run to run; they agree within Monte Carlo error |
| `--outdir` | `experiment1_output` | Output folder |

The simulated grid has 3 × 3 variances × 9 correlations × 9 × 9 reliabilities (6,561 cells); 3,033 combinations satisfy the constraint |ρx1x2| ≤ √(ρ(x1)·ρ(x2)) and are simulated. In the equal-variance variant the grid has 3 × 9 × 9 × 9 = 2,187 cells, of which 1,011 satisfy the constraint. Outputs: `pivot_P_rhoU_gt_rhoD_*.csv` (Step 3, Table 3), `pivot_Mean_RhoU_Minus_RhoD_*.csv` (Step 4, Table 4), and the two threshold tables of Steps 5–6 (`1_Full729_...` and `2_Table9x9_...`).

**Quick check** (a few minutes; Monte Carlo noise is large with few iterations, so only the pattern is comparable):

```bash
python run_experiment1.py --n_subj 50 --n_iter 20 --seed 1 --outdir quick_check
```

**Time and disk space.** Measured full runs (1,000 iterations, `--seed 2026`, 2-core CPU): main grid (unequal variances, N = 50; Tables 3 and 4) about 61 minutes; equal-variance variant (N = 50) about 54 minutes and about 2.6 GB of output (the raw simulated samples `MCSdata_*.csv` are the largest). Time and disk grow with N: at N = 5,000 one iteration over the equal-variance grid took about 30 seconds in a test (about 0.2 GB per iteration), so 100 iterations need roughly 1 hour and 20 GB, and 1,000 iterations roughly 8 hours and 215 GB (these two values are extrapolated).

**Which command reproduces which table.**

| Table | Command (run in `experiment1/`) | Output file |
|---|---|---|
| Table 3 | `python run_experiment1.py --n_subj 50 --n_iter 1000 --seed 2026 --outdir out_T34` | `pivot_P_rhoU_gt_rhoD_*.csv` |
| Table 4 | (same run) | `pivot_Mean_RhoU_Minus_RhoD_*.csv` |
| Supplementary Tables 1–2 | `python run_experiment1.py --variant equal --n_subj 50 --n_iter 1000 --seed 2026 --outdir out_S12` | same two files |
| Supplementary Tables 3–4 | `python run_experiment1.py --variant equal --n_subj 100 --n_iter 1000 --seed 2026 --outdir out_S34` | same two files |
| Supplementary Tables 5–6 | `python run_experiment1.py --variant equal --n_subj 5000 --n_iter 1000 --seed 2026 --outdir out_S56` | same two files |
| Supplementary Table 7 | run Supplementary Tables 5–6 first, then in the same output folder: `python ../step7_P_by_rho_x1x2.py` | `Supp7_PanelA_*.csv`, `Supp7_PanelB_*.csv` |
| Tables 5–6, Supplementary Tables 9–10 | see Experiment 2 above | `Complete_Table5_*`, `Complete_Table6_*` |

**Running the steps manually.** `run_experiment1.py` simply calls the scripts in this order:

1. `step1_simulation.py --n_subj 50 --n_iter 1000` → `multivariate_simulation_stats_<timestamp>_Part_XX.csv` (and raw `MCSdata_*` files).
2. Move the `multivariate_simulation_stats_*.csv` files into a folder `multivariate_simulation_stats/`, then run `step2_merge_batches.py` → `multivariate_simulation_merged_Batch_XX_<timestamp>.csv` (settings `DATA_FOLDER`, `BATCH_SIZE` at the top of the file).
3. Move the merged files into `multivariate_simulation_merged/`.
4. Run `step3_…`, `step4_…`, `step5_…`, `step6_…` in that folder's parent directory. Steps 5 and 6 use `THRESHOLD` (default 0.7).

5. (Supplementary Table 7 only; the driver does not run this step) Run `step7_P_by_rho_x1x2.py` in the same folder: P(ρres > ρdif) for every ρ(x1) × ρ(x2) × ρx1x2 cell (Panels A and B).

Result tables from earlier runs (N = 100 and N = 5,000; equal-variance variant at N = 100) are in `results/experiment1/`.

## 5. Notes

- Differences in the last digits can occur across numpy/pandas versions.
- **Seeds.** The published Experiment 1 results (Tables 3 and 4 and Supplementary Tables 1-7) were generated without a fixed random seed, so they cannot be reproduced digit by digit. Experiment 1 therefore accepts `--seed`; running it with `--seed 2026` gives a reproducible reference run. Its cell values agree with the published values within Monte Carlo error (for example, for Supplementary Tables 1 and 2 at N = 50 with equal variances, the grand means were .652 and .0773 in both the paper and the reference run, and the largest single-cell difference was .024 and .0048, respectively). In the same way, a reference run with `--seed 2026` gave grand means of .592 (Table 3; published .59) and .032 (Table 4; published .03), with largest single-cell differences of .009 and .006. Experiment 2 is seeded (default 2026) and reproduces Tables 5 and 6 and Supplementary Tables 9 and 10 exactly.
- Supplementary-table results for N = 50 are produced by running the commands above with the corresponding options.

## 6. Citation and license

If you use this code, please cite the paper above and the data source:

Jin, H., Hayward, W. G., & Cheung, O. S. (2024). Two faces of holistic face processing: Facilitation and interference underlying part-whole and composite effects. *Journal of Vision, 24*(11), 1–17.

The analysis code is released under the MIT License (see `LICENSE`).

Contact: C.-C. Wang (corresponding author; see the paper for contact details). Questions about the code can also be raised as GitHub Issues.
