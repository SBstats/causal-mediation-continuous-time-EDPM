# Real data analysis (ARIC)

This folder contains the code that reproduces the real-data analysis in paper *"Causal mediation analysis for longitudinal
and survival data in continuous time using Bayesian non-parametric joint
models."* The proposed enriched Dirichlet process mixture (EDPM) joint
model is fit to the ARIC hypertensive-at-baseline cohort, and the
interventional direct, indirect, and total effects of antihypertensive
medication on age-specific cardiovascular-disease (CVD) mortality are
estimated via Monte Carlo g-computation.

> The data file `ARIC_2025.txt` is **not redistributed** with this
> repository. ARIC is available through the NHLBI BioLINCC repository.
> Place your copy of `ARIC_2025.txt` in this folder before running.


## Folder contents

| File | Role |
| --- | --- |
| `EDPM_model_fit.R` | Stage 1: fits the EDPM joint model to ARIC and saves the retained posterior samples. Produces a set of MCMC trace-plot PDFs for diagnostic inspection. |
| `EDPM_G-comp.Rmd`  | Stage 2: reads the saved posterior samples and runs the Monte Carlo g-computation algorithm to produce the interventional direct, indirect, and total effects, the potential survival curves, and the figures and tables in the manuscript. |

The two stages communicate through a single RDS handoff:

- `EDPM_model_fit.R` writes `posterior_samples_EDPM_HypAtBasePopn_N10M4.RDS`.
- `EDPM_G-comp.Rmd` reads the same file from this folder.

Run the two files in order.


## How to run

1. Place `ARIC_2025.txt` in this folder.
2. Run the model-fit stage (recommended: a workstation or HPC node with
   ≥ 16 GB of RAM and ≥ 4 CPU cores; the job uses parallel chains and
   benefits from multiple cores):
   ```bash
   Rscript EDPM_model_fit.R
   ```
   This produces `posterior_samples_EDPM_HypAtBasePopn_N10M4.RDS`
   together with a series of trace-plot PDFs (named
   `traceplot_*.pdf` / `traceplots_*.pdf` / `traceplot_*.png`).
3. Inspect the trace plots to confirm satisfactory MCMC convergence.
4. Knit the g-computation notebook:
   ```bash
   Rscript -e "rmarkdown::render('EDPM_G-comp.Rmd')"
   ```
   or open it in RStudio and click **Knit**. The notebook renders
   tables and figures corresponding to Section 8 of the manuscript and
   writes `causal_effects_plots.pdf` to this folder.


## Software requirements

- **R** (≥ 4.2 recommended).
- **NIMBLE** (latest CRAN release). NIMBLE compiles C++ at runtime, so
  the machine running `EDPM_model_fit.R` must have a working compiler
  in its `PATH`.
- CRAN packages: `sets`, `coda`, `haven`, `plyr`, `tidyverse`, `nlme`,
  `lme4`, `dplyr`, `data.table`, `car`, `ggplot2`, `gridExtra`,
  `bayesplot`, `nimble`, `parallel`.
- The notebook additionally uses `knitr` and `rmarkdown` for rendering.

Install once before running:

```r
install.packages(c(
  "sets", "coda", "haven", "plyr", "tidyverse", "nlme", "lme4",
  "dplyr", "data.table", "car", "ggplot2", "gridExtra", "bayesplot",
  "nimble", "knitr", "rmarkdown"
))
```


## MCMC and analysis settings

Settings used in the manuscript and hard-coded in `EDPM_model_fit.R`:

- **MCMC:** 4 chains × 20,000 iterations each, 17,500 burn-in, thinning
  every 10th post-burn-in draw → Q = 1,000 retained posterior samples
  per chain × 4 chains = 4,000 retained draws total. (The script saves
  the per-chain matrices as a list so the full set is available to the
  g-computation step.)
- **EDPM truncation levels:** outer N = 10, inner M = 4.
- **Spline knots:** ages `c(40, 45, 50, 55, 60, 65, 70, 75, 80, 85)`
  (thin-plate splines).
- **Random seed:** 1234 at the top of each script.


## Output files

After both stages have run, the folder contains:

- `posterior_samples_EDPM_HypAtBasePopn_N10M4.RDS` — retained posterior
  samples (consumed by the g-computation notebook).
- `traceplot_post_log_density.png`,
  `traceplot_ksi_r.pdf`,
  `traceplot_ksi_sr_ALL.pdf`,
  `traceplot_beta_Ti_ALL.pdf`,
  `traceplot_lambda_b_ALL.pdf`,
  `traceplot_sigma_sq_M_t_ALL.pdf`,
  `traceplot_alpha_thet.pdf`,
  `traceplots_theta_{Z,L,M}_t_ALL.pdf`,
  `traceplots_eta_{Z,L,M}_t_ALL.pdf` — MCMC diagnostics.
- `EDPM_G-comp.html` (or `.pdf`, depending on the chosen output format
  in the YAML header) — the rendered g-computation notebook.
- `causal_effects_plots.pdf` — three-panel summary
  figure of the interventional direct, indirect, and total effects.


