#!/bin/bash
# SLURM submission for Study 1 (correct specification), BLCJM (parametric) model, n = 1500.
# Cluster-specific values (account, qos, email, mem, time, module load) must be
# adapted to your environment. See README.md for guidance.

#SBATCH --job-name=sim_true_param_n1500
#SBATCH --ntasks=1
#SBATCH --mem=32GB
#SBATCH --time=25:00:00                                 # hrs:min:sec
#SBATCH --array=1-500
#SBATCH --mail-type=ALL                                 # NONE, BEGIN, END, FAIL, ALL
#SBATCH --mail-user=YOUR_EMAIL@example.com
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --qos=YOUR_QOS

date; hostname; pwd

mkdir -p results_true_param_n1500

# Load R module (cluster-specific; replace with the appropriate module/version)
module load R

Rscript sim_true_param_n1500.R
