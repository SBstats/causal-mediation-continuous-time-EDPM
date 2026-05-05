# causal-mediation-continuous-time-EDPM

Code for the paper *"Causal mediation analysis for longitudinal and
survival data in continuous time using Bayesian non-parametric joint
models"* (Bhandari, Daniels, and Siddique).

> ⚠️ **This README is a placeholder.** A more complete top-level README
> will be added once the real-data analysis code lands. For now, see
> the per-folder README below.

## Repository layout

| Folder | Status | Description |
| --- | --- | --- |
| [`simulation/`](simulation/) | available | Code that reproduces the simulation studies in Section 7 of the paper (EDPM vs. parametric BLCJM under correct specification, functional-form misspecification, and latent-class misspecification). See [`simulation/README.md`](simulation/README.md) for details on how to run the SLURM array jobs and knit the post-processing notebooks. |
| `real data analysis/` | coming soon | Code that reproduces the ARIC application in Section 8. To be added. |

## Citation

If you use this code, please cite the paper. A `CITATION.cff` and full
bibliographic entry will be added in a later commit.
