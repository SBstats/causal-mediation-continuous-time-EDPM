# causal-mediation-continuous-time-EDPM

Code for the paper *"Causal mediation analysis for longitudinal and
survival data in continuous time using Bayesian non-parametric joint
models"* (Bhandari, Daniels, and Siddique).


## Repository layout

| Folder | Description |
| --- | --- |
| [`simulation/`](simulation/) | Code that reproduces the simulation studies of the paper (EDPM vs. parametric BLCJM under correct specification, functional-form misspecification, and latent-class misspecification). See [`simulation/README.md`](simulation/README.md) for instructions on running the SLURM array jobs and knitting the post-processing notebooks. |
| [`real data analysis/`](real%20data%20analysis/) | Code that reproduces the ARIC application in Section 8 of the paper. Two stages: (1) `EDPM_model_fit.R` fits the EDPM joint model and saves the posterior samples; (2) `EDPM_G-comp.Rmd` runs the g-computation step and produces the figures and tables. See [`real data analysis/README.md`](real%20data%20analysis/README.md) for details. |

The data file `ARIC_2025.txt` used in both folders is **not
redistributed** with this repository. ARIC is available through the
NHLBI BioLINCC repository.

## Citation

If you use this code, please cite the paper. 
