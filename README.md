# Estimating the effective reproduction number in agent-based epidemic simulations

Code and data for the manuscript *"Revisiting practical challenges in estimating the effective reproduction number using realistic agent-based network epidemic simulations"* (Najafzadehkhoei, Zhang, Cori, Milando, Vega Yon; submitted to BMC Infectious Diseases).

We simulate SEIR epidemics in 1,000,000 agents with [epiworldR](https://github.com/UofUEpiBio/epiworldR) (version 0.19.0), compute the reproduction number directly from the recorded transmission events, and compare it with the Cori and Wallinga–Teunis estimators (EpiEstim). The comparison covers:
- 4 values of R0: 1.5, 2, 3 and 5
- 2 contact structures: homogeneous mixing and an Erdős–Rényi network
- 2 incidence definitions: infection (S→E) and onset of infectiousness (E→I)
- complete reporting, 70% reporting, and reporting delays
- 1,000 simulations per scenario

## Contents

```
R/          analysis code (simulation, estimation, metrics, figures)
slurm/      Slurm scripts for each step, settings (env.sh), and run_all.sh
data/       released simulation output (about 80 MB)
  merged_150d/          the 150-day simulations used in the paper
  continuation_250d/    the same epidemics continued to day 250 (used only for the R0 = 1.5 depletion day)
results/    summary tables and every number quoted in the text
figures/    the data figures of the paper, as PDF and PNG
session_info.txt   R and package versions used
```

## Three ways to check the results

1. **Look at the summary tables and figures.** `results/` and `figures/` hold the outputs behind every table, figure and number in the paper (see the mapping below).
2. **Rerun the analysis from the released simulations (no simulation needed).** Copy the data into a working folder and run steps 04–07:
   ```bash
   mkdir -p output && cp -r data/merged_150d/* output/
   bash slurm/run_all.sh from-data
   ```
3. **Rerun everything, including the simulations.** Runs steps 01–07:
   ```bash
   bash slurm/run_all.sh full
   ```

Run all commands from the repository root. Before submitting:
- Set your cluster's account and partition: `export SBATCH_ACCOUNT=...` and `export SBATCH_PARTITION=...`.
- Edit the `module load` line in `slurm/env.sh` for your cluster.
- Results are written to `output/`. Set `RECHECK_BASE` to use another folder.

On our cluster (Slurm, many nodes) the full run took about 4 hours of wall time. The simulation step is 320 tasks of 4 CPUs each.

## Requirements

- R 4.5.2; package versions are listed in `session_info.txt`.
- epiworldR **0.19.0** or later. Earlier versions let exposed agents transmit in the network model, so they give different network results. Install with:
  ```r
  install.packages("epiworldR", repos = c("https://uofuepibio.r-universe.dev", "https://cloud.r-project.org"))
  ```
- Other R packages: EpiEstim, igraph, dplyr, tidyr, readr, tibble, ggplot2, ggridges, patchwork.
- A Slurm cluster to run the full pipeline. The figure step needs about 128 GB of memory, because it reads all delay-analysis estimates.

## Pipeline

| Step | Slurm script | R script | What it does |
|---|---|---|---|
| 01 | `01_simulate.sh` | `R/simulate_summaries.R` | Simulates the epidemics: 2 models × 4 R0 × 40 chunks of 25 runs. Saves daily incidence, generation intervals, true Rt and susceptible counts. |
| 02 | `02_merge.sh` | `R/merge_sim_chunks.R` | Merges the chunks into `prep_nsim1000/` and `saved_data/`. |
| 03 | `03_true_rt_onset.sh` | `R/build_true_rt_onset.R` | Re-indexes the true Rt by onset of infectiousness, for the E→I series. |
| 04 | `04_main.sh` | `R/run_main_task.R` | Cori and Wallinga–Teunis on the complete series, and with 70% reporting. |
| 05 | `05_delays.sh` | `R/run_nowcast_task.R` | Reporting delays: estimates from the data available on each day T = 15–75. |
| 06 | `06_figures.sh` | `R/paper_figures.R`, `R/mae_coverage_analysis.R`, `R/illustration_incidence.R` | All data figures. |
| 07 | `07_numbers.sh` | `R/report_numbers.R`, `R/paper_numbers.R`, `R/paper_text_numbers.R` | Depletion days, delay ratios, error and coverage tables, and every number quoted in the text. |

Shared functions (delay distribution, reporting triangle, true-Rt alignment, Wallinga–Teunis intervals) are in `R/reporting_triangle.R`.

## Where each result in the paper comes from

Numbering follows the submitted manuscript. A rerun writes figures to `output/paper_figures/` and tables to `output/report/` (or the same folders under `$RECHECK_BASE`). In `figures/`, each file name ends with the name the code gives it, e.g. `Fig8_delays_network_onset__fig_delay_ridges_partial_EI.pdf` is `fig_delay_ridges_partial_EI.pdf`.

| Paper | Produced by | File |
|---|---|---|
| Figure 3 (true vs observed incidence) | `R/illustration_incidence.R` | `output/paper_figures/illustration_true_vs_observed_incidence.pdf` (see note 1) |
| Figure 6, Figure 7 (network, onset and infection incidence) | `make_no_delay_figures()` in `R/paper_figures.R` | `figures/main/Fig6_…`, `Fig7_…` |
| Figure 8 (delays, network, onset) | `make_delay_figures()` in `R/paper_figures.R` | `figures/main/Fig8_…` |
| Table 1 (parameters) | `R/simulate_summaries.R`, `R/reporting_triangle.R` | — |
| Table 2 (reporting completeness) | `delay_pmf_gamma()`, `delay_pmf_summary()` in `R/reporting_triangle.R` | — |
| Figures S2–S3 (homogeneous mixing) | `make_no_delay_figures()` | `figures/additional_file_1/FigS2_…`, `FigS3_…` |
| Figures S4–S6 (other delay results) | `make_delay_figures()` | `figures/additional_file_1/FigS4_…` to `FigS6_…` |
| Table S1 (error over 150 days) | `R/paper_numbers.R` | `results/paper_mae_coverage.csv` (rows with `window == "full"`) |
| Figures S7–S10 (daily error) | `R/mae_coverage_analysis.R` | `figures/additional_file_1/FigS7_…` to `FigS10_…` |
| Error and coverage, days 15–75 | `R/paper_numbers.R` | `results/paper_mae_coverage.csv` (rows with `window == "focus"`) |
| Delay ratios (medians of estimate ÷ true Rt) | `R/report_numbers.R` | `results/ridge_medians.csv` |
| Depletion, peak and final-size days | `R/report_numbers.R` | `results/depletion_milestones.csv` |
| Numbers quoted in the text | `R/paper_text_numbers.R` | `results/paper_text_numbers.txt` |

Figures 1, 2, 4 and 5, and the method illustration in Additional file 1, are schematic diagrams drawn for the manuscript. They are not produced by this code.

Note 1: the manuscript's Figure 3 was drawn from an earlier simulation set with the same model. Rerunning the script draws the same kind of figure from the released 150-day data.

## Implementation details

These describe exactly what the code does.

- **True Rt.**
  - Computed for each run from the recorded infector–infectee pairs: the mean number of direct secondary infections among the agents infected on day t (`truth_case` in `R/simulate_summaries.R`).
  - Only infections that happen within the 150 simulated days are counted, so true Rt is incomplete for cohorts infected in the last two to three weeks while an epidemic is still growing.
  - For the E→I incidence series, the true Rt is re-indexed by onset of infectiousness using the latent-period distribution (geometric, p = 1/4; `truth_case_by_onset()` in `R/reporting_triangle.R`), not each agent's own onset day.
- **Generation interval.**
  - Each pair's interval is the infectee's infection date minus the infector's infection date (S→E to S→E). Same-day pairs are dropped.
  - The mean and SD are pooled within each run and passed to EpiEstim as a parametric (discretised gamma) interval.
  - The same interval is used for both methods and both incidence definitions.
- **Cori.** `EpiEstim::estimate_R` with EpiEstim's default 7-day windows and default prior. The 95% interval is the posterior credible interval.
- **Wallinga–Teunis.**
  - The point estimate comes from `EpiEstim::wallinga_teunis` (7-day windows).
  - The 95% interval comes from `wt_ci_fast()` in `R/reporting_triangle.R`. It uses 100 Monte Carlo draws of each case's infector day: the same algorithm as EpiEstim's own interval, drawn per day for speed.
  - It reflects uncertainty in who infected whom only.
- **No right-truncation correction** is applied to either method.
- **Time alignment.**
  - Complete-series analysis (Figures 6–7, S2–S3, error and coverage): each 7-day-window estimate is compared with the true Rt at the window's middle day.
  - Delay analysis (Figure 8, S4–S6): the estimate for the window [t−6, t] is compared with the true Rt on day t, the window's last day.
- **Coverage.** For each run and day, the code checks whether the true Rt is inside that method's own 95% interval. This is averaged over the 1,000 runs, then over the days in the window.
- **Shaded bands in the figures** are the 2.5th–97.5th percentiles of the point estimates across the 1,000 runs. They are not used for coverage.
- **Reporting delays.**
  - Each delay is a Gamma draw (CV 0.75; mean 2, 3.5 or 7 days) rounded to whole days.
  - The probabilities for 0–21 days are rescaled to sum to one, which is the same as redrawing delays longer than 21 days.
  - Each day's cases are split across delays by one multinomial draw, with a fixed seed.
  - A case from day t with delay d appears in the data on day t + d, recorded under day t.
- **Underreporting.** Binomial thinning with p = 0.7 of each day's count, with a fixed seed per run.
- **Contact network.**
  - One Erdős–Rényi graph, G(n, p) with n = 10⁶ and p = 20/(n − 1), generated with a fixed seed. The same graph is used for all runs and all R0 values.
  - The per-contact transmission probability is β = R0 × (1/7) / 20 in both models.
- **Random seeds.** Simulations use seed 1234 + 100,000 × chunk.
- **Depletion day.**
  - Defined as the first day with S/N ≤ 0.9 in each run, summarised by the median across runs; runs that never reach it count as later than every day.
  - At R0 = 1.5 this day falls after day 150, so it is read from the same epidemics continued to day 250 (`data/continuation_250d`, set through `DEPLETION_BASE`). Those runs use the same seeds, and their first 150 days are identical to the released 150-day runs.
  - To regenerate the continuation:
    ```bash
    RECHECK_BASE=$PWD/output_250d SIM_NDAYS=250 sbatch slurm/01_simulate.sh
    RECHECK_BASE=$PWD/output_250d sbatch slurm/02_merge.sh
    ```

## Released data

`data/merged_150d/prep_nsim1000/prep_<model>_R0_<R0>.rds`, one file per scenario (`model` is `full` = homogeneous mixing or `partial` = network). Each file holds:
- `incidence`: daily S→E and E→I counts per run.
- `gi_tbl`: generation-interval mean, SD and number of pairs per run.
- `truth_case`: true Rt per infection-day cohort per run.

`data/merged_150d/saved_data/` holds:

| File | Contents |
|---|---|
| `true_rt_persim_*.csv` | True Rt per run and day, infection-indexed |
| `true_rt_persim_onset_*.csv` | True Rt per run and day, onset-indexed |
| `*_rt_ci*.rds` | Summaries of true Rt across runs |
| `*_total_hist.rds` | Daily counts in each disease state |
| `*_metadata.rds` | Simulation settings |

The per-run estimates from steps 04–05 (about 1.5 GB) are not included; the pipeline regenerates them. `TO BE ADDED: archive DOI (e.g. Zenodo) for the full outputs.`

## Citation and licence

If you use this code, please cite the manuscript (citation to be added on publication) and epiworldR: Meyer D, Vega Yon GG. epiworldR: Fast agent-based epi models. *Journal of Open Source Software* 2023;8(90):5781.

`TO BE ADDED: licence.`
