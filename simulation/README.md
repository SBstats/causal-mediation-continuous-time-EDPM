# Simulation studies

This folder contains the code that implements the simulation studies in the paper *"Causal mediation analysis for longitudinal
and survival data in continuous time using Bayesian non-parametric joint
models."* The studies compare the proposed enriched Dirichlet process
mixture (EDPM) joint model with a parametric two-class Bayesian latent
class joint model (BLCJM) under three data-generating scenarios:

| Scenario | Manuscript label | What it tests |
| --- | --- | --- |
| `true`  | Study 1   | Correct model specification (BLCJM is the truth) |
| `miss1` | Study 2a  | Functional-form misspecification (quadratic + interaction terms in baseline covariates that the BLCJM cannot represent) |
| `miss2` | Study 2b  | Latent-class misspecification (data drawn from a 10-class DGP; BLCJM fit with 2 classes) |

Each scenario is run for both the EDPM (`edpm`) and the BLCJM (`param`),
giving six (scenario, model) pairs in total. Every pair is run as a
500-replicate SLURM array.

The simulation is **anchored to the ARIC cohort study** — model
parameters are extracted from a BLCJM fit to ARIC and treated as the
data-generating ground truth. ARIC visit-age sequences are sampled via
the Bayesian bootstrap so the simulated cohorts retain ARIC's irregular
visit pattern.

> The data file `ARIC_2025.txt` is **not redistributed** with this
> repository. ARIC is available through the NHLBI BioLINCC repository.
> Place your copy of `ARIC_2025.txt` in this folder before running.


## Folder contents

The folder contains 18 files organised in three triplets per scenario:

| Run script (`.R`) | SLURM submission (`.sbatch`) | Post-processing notebook (`.Rmd`) |
| --- | --- | --- |
| `sim_true_edpm_n1500.R`   | `sim_true_edpm_n1500.sbatch`   | `sim_true_edpm_n1500-Bias,MSE,Coverage.Rmd`   |
| `sim_true_param_n1500.R`  | `sim_true_param_n1500.sbatch`  | `sim_true_param_n1500-Bias,MSE,Coverage.Rmd`  |
| `sim_miss1_edpm_n1500.R`  | `sim_miss1_edpm_n1500.sbatch`  | `sim_miss1_edpm_n1500-Bias,MSE,Coverage.Rmd`  |
| `sim_miss1_param_n1500.R` | `sim_miss1_param_n1500.sbatch` | `sim_miss1_param_n1500-Bias,MSE,Coverage.Rmd` |
| `sim_miss2_edpm_n1500.R`  | `sim_miss2_edpm_n1500.sbatch`  | `sim_miss2_edpm_n1500-Bias,MSE,Coverage.Rmd`  |
| `sim_miss2_param_n1500.R` | `sim_miss2_param_n1500.sbatch` | `sim_miss2_param_n1500-Bias,MSE,Coverage.Rmd` |

Within each row:

- The `.R` script is run once per replicate (one SLURM array task = one
  replicate). It generates a synthetic dataset, fits the corresponding
  model, performs the g-computation step, and appends a single row of
  posterior summaries to the scenario's output file.
- The `.sbatch` file submits the array (1..500) to a SLURM cluster.
- The `.Rmd` notebook is knit **once**, after all 500 replicates have
  finished, to compute bias / MSE / coverage / interval-width tables.

This pass covers `n = 1500` only. See [Reproducing n = 2500](#reproducing-n--2500) below.


## Mapping to manuscript results

| File pair | Manuscript | True effects table | Comparison table |
| --- | --- | --- | --- |
| `sim_true_*` (EDPM, BLCJM)  | Section 7 / Study 1   | Tab. `Tab:TrueEffects_Study1`  | Tab. `Tab:Study1_Results`  |
| `sim_miss1_*` (EDPM, BLCJM) | Section 7 / Study 2a  | Tab. `Tab:TrueEffects_Study2a` | Tab. `Tab:Study2a_Results` |
| `sim_miss2_*` (EDPM, BLCJM) | Section 7 / Study 2b  | Tab. `Tab:TrueEffects_Study2b` | Tab. `Tab:Study2b_Results` |

Each `Study*_Results` table contains one (estimand × n × age) row pair
per scenario — one for the EDPM and one for the BLCJM. The two
post-processing notebooks for a given scenario are knit independently
and the two output tables are then combined manually for the
manuscript.


## Software requirements

- **R** 
- **NIMBLE** (latest CRAN release). NIMBLE compiles C++ at runtime, so
  the compute node must have a working compiler in its `PATH`.
- CRAN packages used by every script: `data.table`, `ggplot2`,
  `truncnorm`, `mvtnorm`, `MCMCpack`, `nimble`, `dplyr`, `survival`,
  `survminer`, `tidyr`, `knitr`.
- A **SLURM** cluster (or another scheduler with array-job support).

Install the R packages once before submitting jobs, e.g.

```r
install.packages(c(
  "data.table", "ggplot2", "truncnorm", "mvtnorm",
  "MCMCpack", "dplyr", "survival", "survminer",
  "tidyr", "knitr", "nimble"
))
```


## How to run

Each `.sbatch` file ships with three placeholders that **you must edit**
to match your cluster:

| Placeholder | Replace with |
| --- | --- |
| `YOUR_EMAIL@example.com` | The email address SLURM should notify on `--mail-type=ALL` |
| `YOUR_ACCOUNT`           | Your SLURM `--account` (cluster billing/group) |
| `YOUR_QOS`               | The `--qos` (quality of service) appropriate for long-running jobs |

You may also need to adjust:

- `--mem` and `--time` (defaults reflect the resources used on the
  original cluster; they are starting points, not guarantees);
- `module load R` (replace with the appropriate module/version on your
  cluster).

Step by step:

1. Place `ARIC_2025.txt` in this folder.
2. Edit each `.sbatch` file as described above.
3. Submit one scenario at a time, e.g.
   ```bash
   sbatch sim_true_edpm_n1500.sbatch
   ```
   Each `sbatch` launches a 500-task array. Each task writes one row
   of posterior summaries to
   `results_<scenario>_<model>_n1500/results.txt`. The output directory
   is created automatically by the `mkdir -p` line in the submission
   script.
4. After all 500 tasks finish for a scenario, knit the matching
   `-Bias,MSE,Coverage.Rmd` (e.g. via RStudio, or
   `Rscript -e "rmarkdown::render('sim_true_edpm_n1500-Bias,MSE,Coverage.Rmd')"`).
   The notebook reads from the same `results_*` directory and produces
   the bias / MSE / coverage tables.


## MCMC and simulation settings

Settings used in the manuscript and hard-coded in the scripts (do not
modify these without re-deriving the corresponding manuscript text):

- **Replicates per scenario:** R = 500.
- **MCMC:** 4 chains × 12,500 iterations each, 10,000 burn-in, thinning
  every 10th post-burn-in draw → Q = 1,000 retained posterior samples
  per replicate.
- **EDPM truncation levels:** outer N = 10, inner M = 4.
- **Monte Carlo size for g-computation:** C* = 10,000 simulated subjects
  per posterior draw.
- **Random seed:** 1234 at the top of each script (per-replicate seeds
  are derived from the SLURM array task ID).


## Reproducing n = 2500

The repository ships with `n = 1500` scripts only. To reproduce the
manuscript's `n = 2500` rows you must:

1. In each `sim_*_n1500.R` script, change the line
   ```r
   replicated_data_sample_size = 1500
   ```
   to
   ```r
   replicated_data_sample_size = 2500
   ```
2. Update the output directory in **both** the matching `.R` script
   (`txt.title = paste0("results_<scenario>_<model>_n1500/results.txt")`)
   and the matching `.sbatch` file (the `mkdir -p ...` line) to use
   `n2500` in place of `n1500`.
3. Update the `data.table::fread(...)` path in the matching `.Rmd`
   notebook to read from the new `n2500` directory.
4.  Save each modified file with the `n2500` suffix (e.g.
   `sim_true_edpm_n2500.R`, `sim_true_edpm_n2500.sbatch`,
   `sim_true_edpm_n2500-Bias,MSE,Coverage.Rmd`) so the n=1500 and
   n=2500 versions live side by side.


## Output file structure

Each `results_<scenario>_<model>_n1500/results.txt` is a tab-separated
file. The header is written by the first array task (`run_ID == 1`) and
each subsequent task appends one row.

- **`true_*` scenarios** (28 columns): `run_ID`, then nine triplets of
  `<estimand>_Age<a>_post_mean`, `<estimand>_Age<a>_lowerCI`,
  `<estimand>_Age<a>_upperCI` for `estimand ∈ {IDE, IIE, TE}` and
  `a ∈ {55, 65, 75}`.
- **`miss1_*` and `miss2_*` scenarios** (55 columns): the same 28
  columns as above, plus 27 additional columns reporting posterior
  summaries of the potential survival probabilities
  `S_{z, z*}`, `S_{z, z}`, and `S_{z*, z*}` at the same three ages.

Posterior summaries are the **mean** and the equal-tailed **2.5 / 97.5**
quantiles of the retained MCMC draws.


