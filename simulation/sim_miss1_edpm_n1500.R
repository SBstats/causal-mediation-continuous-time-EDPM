# =====================================================================
# sim_miss1_edpm_n1500.R
#
# Study 2a (functional form misspecification), EDPM model, sample size
# n = 1500. The data-generating process includes quadratic and
# interaction terms in the baseline covariates that the BLCJM cannot
# capture.
#
# Each task in the SLURM array (1..500) generates one replicate dataset
# from the misspecified DGP and fits the EDPM. Posterior summaries
# (IDE, IIE, TE plus potential survival probabilities at each evaluation
# age) are appended as one row to results_miss1_edpm_n1500/results.txt.
# After all 500 tasks complete, the matching post-processing notebook
# (sim_miss1_edpm_n1500-Bias,MSE,Coverage.Rmd) reads this file and
# produces bias, MSE, coverage, and interval-width summaries.
#
# To reproduce the n = 2500 results from the manuscript, change
# `replicated_data_sample_size` to 2500 and update the output directory
# accordingly (see README.md).
# =====================================================================

# -------------------- Prepare for simulation ------------------------- #

run_ID = as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))


txt.title = paste0("results_miss1_edpm_n1500/results.txt")
if (run_ID == 1) {
  df = data.frame(matrix(ncol = 55, nrow = 0))                 #each row contains results from each replication/dataset/run
  df_col_names = c("run_ID",
                   "IDE_Age55_post_mean", "IDE_Age55_lowerCI", "IDE_Age55_upperCI",
                   "IIE_Age55_post_mean", "IIE_Age55_lowerCI", "IIE_Age55_upperCI",
                   "TE_Age55_post_mean", "TE_Age55_lowerCI", "TE_Age55_upperCI",
                   "IDE_Age65_post_mean", "IDE_Age65_lowerCI", "IDE_Age65_upperCI",
                   "IIE_Age65_post_mean", "IIE_Age65_lowerCI", "IIE_Age65_upperCI",
                   "TE_Age65_post_mean", "TE_Age65_lowerCI", "TE_Age65_upperCI",
                   "IDE_Age75_post_mean", "IDE_Age75_lowerCI", "IDE_Age75_upperCI",
                   "IIE_Age75_post_mean", "IIE_Age75_lowerCI", "IIE_Age75_upperCI",
                   "TE_Age75_post_mean", "TE_Age75_lowerCI", "TE_Age75_upperCI",
                   "Szzstar_Age55_post_mean", "Szzstar_Age55_lowerCI", "Szzstar_Age55_upperCI",
                   "Szz_Age55_post_mean", "Szz_Age55_lowerCI", "Szz_Age55_upperCI",
                   "Szstarzstar_Age55_post_mean", "Szstarzstar_Age55_lowerCI", "Szstarzstar_Age55_upperCI",
                   "Szzstar_Age65_post_mean", "Szzstar_Age65_lowerCI", "Szzstar_Age65_upperCI",
                   "Szz_Age65_post_mean", "Szz_Age65_lowerCI", "Szz_Age65_upperCI",
                   "Szstarzstar_Age65_post_mean", "Szstarzstar_Age65_lowerCI", "Szstarzstar_Age65_upperCI",
                   "Szzstar_Age75_post_mean", "Szzstar_Age75_lowerCI", "Szzstar_Age75_upperCI",
                   "Szz_Age75_post_mean", "Szz_Age75_lowerCI", "Szz_Age75_upperCI",
                   "Szstarzstar_Age75_post_mean", "Szstarzstar_Age75_lowerCI", "Szstarzstar_Age75_upperCI")
  colnames(df) = df_col_names
  write.table(df, file = txt.title, sep = "\t", row.names = FALSE, col.names = TRUE)
}


# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ----------LOAD CODE FOR ONE REPLICATION HERE----------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------
# ------------------------------------------------------------------------------


#-------------------------------------------------------------------------------------------------------------------#
#------------------------------------------------Fit Models in the observed dataset-------------------------------------------------#




set.seed(1234)   # this will be reset later during data generation

# Pick up user library path on the compute node, if R_LIBS_USER is set
.libPaths(c(Sys.getenv("R_LIBS_USER"), .libPaths()))

# Load packages
library(data.table)
library(ggplot2)
library(truncnorm)
library(mvtnorm)
library(MCMCpack)
library(nimble, warn.conflicts = FALSE)

# Enable Nimble options for saving intermediates and verbose output
nimbleOptions(saveIntermediates = TRUE)  # Saves generated C++ code files
nimbleOptions(verbose = TRUE)           # Provides detailed compilation output




#############################################################################
#############Load data for analysis##############################

ARIC_DATA = read.delim("ARIC_2025.txt")

ARIC_workdf =  data.frame(ARIC_DATA)
head(ARIC_workdf)

# Define Mean BP
MeanBP = (ARIC_workdf$SBP + ARIC_workdf$DBP)/2
ARIC_workdf$MeanBP = MeanBP




setDT(ARIC_workdf)
ARIC_workdf_wide = dcast(ARIC_workdf, ID_FINAL + SEX+ EDU +RACE + ENROLL_YR + BIRTH_YR + LAST_CONTACT_YR
                         ~ EXAM, 
                         value.var = c("AGE", "BMI", "FOLLOWUPYRS",
                                       "RXHYP","SMOKE_STATUS_BIN",
                                       "MeanBP",
                                       "CVD_DTH","TOT_DTH", "GLUCOSE",
                                       "HXDIAB","TOT_HDL_CHL_RATIO"))

# Define DIAB at baseline
diab_baseline = ifelse(ARIC_workdf_wide$GLUCOSE_1 >= 126 | ARIC_workdf_wide$HXDIAB_1 ==1, 1,0) 

ARIC_workdf_wide$diab_baseline = diab_baseline
head(ARIC_workdf_wide)


#................................CREATE OUTCOME VARIABLES............................//

#delta indicates CVD death vs censoring

delta = ARIC_workdf_wide$CVD_DTH_1
ARIC_workdf_wide$delta = delta


ARIC_workdf$delta = ARIC_workdf$CVD_DTH




ageAtDeathOrCensor = ARIC_workdf_wide$AGE_1 + ARIC_workdf_wide$FOLLOWUPYRS_1 #baseline age + follow-up years remaining at visit 1
ARIC_workdf_wide$T_i = ageAtDeathOrCensor





ARIC_workdf$T_i <- ave(rep(ageAtDeathOrCensor, table(ARIC_workdf$ID_FINAL)), ARIC_workdf$ID_FINAL, FUN = rep)

#head(ARIC_workdf_wide)









##################################################################################
#### INPUT DATA (Individuals who are hypertensive (at baseline) in ARIC) #########

# ARIC_workdf = na.omit(ARIC_workdf)
# ARIC_workdf_wide = ARIC_workdf_wide[ARIC_workdf_wide$ID_FINAL %in% unique(ARIC_workdf$ID_FINAL),]


library(dplyr)
#Create a new variable hyp_at_baseline
ARIC_workdf <- ARIC_workdf %>%
  group_by(ID_FINAL) %>%
  mutate(hyp_at_baseline = ifelse(row_number() == 1 & (SBP >= 140 | DBP >= 90), 1, 0))
#Extract IDs with hyp_at_baseline == 1
ID_ARIC_hyp_at_baseline <- ARIC_workdf %>%
  filter(hyp_at_baseline == 1) %>%
  select(ID_FINAL) %>%
  unique()
ID_ARIC_hyp_at_baseline = as.vector(unlist(ID_ARIC_hyp_at_baseline))



# Update ARIC
ARIC_workdf = ARIC_workdf[ARIC_workdf$ID_FINAL %in% ID_ARIC_hyp_at_baseline,]
ARIC_workdf_wide = ARIC_workdf_wide[ARIC_workdf_wide$ID_FINAL %in% ID_ARIC_hyp_at_baseline,]

#############################################################################
#############################################################################


#------------------------------L0 matrix in long format-------------------

# Miss1: Standardize BMI for quadratic/interaction terms
mean_BMI_ARIC <- mean(ARIC_workdf$BMI, na.rm = TRUE)
sd_BMI_ARIC <- sd(ARIC_workdf$BMI, na.rm = TRUE)

L0_df_long = data.frame(ID_FINAL = ARIC_workdf$ID_FINAL,
                        intercept = rep(1,length(ARIC_workdf$ID_FINAL)),
                        SEX = ARIC_workdf$SEX,    # BINARY
                        BMI = ARIC_workdf$BMI,    #CONTINUOUS
                        BMI_sq = ((ARIC_workdf$BMI - mean_BMI_ARIC) / sd_BMI_ARIC)^2,           # CONTINUOUS (standardized BMI squared)
                        BMI_SEX = ((ARIC_workdf$BMI - mean_BMI_ARIC) / sd_BMI_ARIC) * ARIC_workdf$SEX)  # CONTINUOUS (standardized BMI x SEX interaction)


head(L0_df_long)


#------------------------------L0 matrix in wide format-------------------

L0_df_wide = data.frame(ID_FINAL = ARIC_workdf_wide$ID_FINAL,
                        intercept = rep(1,length(ARIC_workdf_wide$ID_FINAL)),
                        SEX = ARIC_workdf_wide$SEX,             # BINARY
                        BMI = ARIC_workdf_wide$BMI_1,
                        BMI_sq = ((ARIC_workdf_wide$BMI_1 - mean_BMI_ARIC) / sd_BMI_ARIC)^2,
                        BMI_SEX = ((ARIC_workdf_wide$BMI_1 - mean_BMI_ARIC) / sd_BMI_ARIC) * ARIC_workdf_wide$SEX)

head(L0_df_wide)





#------------------------------Upadate all datasets by removing some duplicated rows with NAs-------------------





final_input_ID = na.omit(L0_df_wide)$ID_FINAL

message("The sample size for the analysis is: ", length(final_input_ID), ".\n")


# Update baseline covariates
L0_df_wide = na.omit(L0_df_wide)[,2:ncol(L0_df_wide)]     # removing ID column from input vector
L0_df_long = L0_df_long[L0_df_long$ID_FINAL %in% final_input_ID,]
L0_df_long = L0_df_long[,2:ncol(L0_df_long)]              # removing ID column from input vector


# Update ARIC
ARIC_workdf = ARIC_workdf[ARIC_workdf$ID_FINAL %in% final_input_ID,]
ARIC_workdf_wide = ARIC_workdf_wide[ARIC_workdf_wide$ID_FINAL %in% final_input_ID,]




#------------------------------Survival data long format-------------------
survival_df = data.frame(T_i = ARIC_workdf$T_i, 
                         delta_i = ARIC_workdf$delta)

head(survival_df)



#------------------------------Survival data long format-------------------
survival_df_wide = data.frame(T_i = ARIC_workdf_wide$T_i, 
                              delta_i = ARIC_workdf_wide$delta)

head(survival_df_wide)


#------------------------------Longitudinal data long format-------------------
longitudinal_df = data.frame(Z = ARIC_workdf$RXHYP, 
                             L = ARIC_workdf$SMOKE_STATUS_BIN, 
                             M = ARIC_workdf$MeanBP)

head(longitudinal_df)

timepoints = ARIC_workdf$AGE

message("First six timepoints (Ages in a long format): \n")

head(timepoints)






#------------------------------Longitudinal data wide format-------------------
longitudinal_df_wide = data.frame(Z_1 = ARIC_workdf_wide$RXHYP_1,
                                  Z_2 = ARIC_workdf_wide$RXHYP_2,
                                  Z_3 = ARIC_workdf_wide$RXHYP_3,
                                  Z_4 = ARIC_workdf_wide$RXHYP_4,
                                  Z_5 = ARIC_workdf_wide$RXHYP_5,
                                  L_1 = ARIC_workdf_wide$SMOKE_STATUS_BIN_1,
                                  L_2 = ARIC_workdf_wide$SMOKE_STATUS_BIN_2,
                                  L_3 = ARIC_workdf_wide$SMOKE_STATUS_BIN_3,
                                  L_4 = ARIC_workdf_wide$SMOKE_STATUS_BIN_4,
                                  L_5 = ARIC_workdf_wide$SMOKE_STATUS_BIN_5,
                                  M_1 = ARIC_workdf_wide$MeanBP_1,
                                  M_2 = ARIC_workdf_wide$MeanBP_2,
                                  M_3 = ARIC_workdf_wide$MeanBP_3,
                                  M_4 = ARIC_workdf_wide$MeanBP_4,
                                  M_5 = ARIC_workdf_wide$MeanBP_5)

head(longitudinal_df_wide)




#Ti_reg_design_mat = cbind(L0_df_wide[-1], longitudinal_df_wide)   # L0_df_wide without intercept for the Cox model
#Ti_reg_design_mat[is.na(Ti_reg_design_mat)] = 0

Ti_reg_design_mat = L0_df_wide[-1]   # L0_df_wide without intercept for the Cox model





##################################################################################
########################### Thin Plate Splines ###################################

num_subj = length(unique(ARIC_workdf$ID_FINAL))
num_data_points = nrow(ARIC_workdf)

get_thinPlateSplines_basis = function(knots_vec,                                # common spline knots for everyone
                                      timepoints_vec                            # individual specific visit times/ages
){
  Omega = (abs(outer(knots_vec, knots_vec,"-")))^3                            # D*D matrix where (f,g)th element is |q_f - q_g|^3
  svd.Omega_all = svd(Omega)                                                  # svd decomposition of Omega
  sqrt.Omega_all = t(svd.Omega_all$v %*% (t(svd.Omega_all$u)) * sqrt(svd.Omega_all$d))
  
  B_iD = (abs(outer(timepoints_vec, knots_vec,"-")))^3          # need to pass timepoints for each individual separately to get n_i * D matrix
  
  B_i = t(solve(sqrt.Omega_all, t(B_iD)))
  
  return(B_i)
  
}





knots = c(50, 55, 60, 65, 70, 75, 80)
age_landmarks_list =  split(ARIC_workdf$AGE, ARIC_workdf$ID_FINAL)          # Split the dataframe by ID and extract the age landmark values into a list
Bi_list = lapply(age_landmarks_list, get_thinPlateSplines_basis, knots_vec = knots) # Each element of the list is B_i matrix for subject i
head(Bi_list)




#  Calculate the number of rows in each matrix in Bi_list
age_landmarks_per_subj_vec = as.numeric(sapply(Bi_list, function(mat) nrow(mat)))
head(age_landmarks_per_subj_vec)

# Stack all matrices in Bi_list row-wise
Bi_stacked_matrix = do.call(rbind, Bi_list)
head(Bi_stacked_matrix)

# Create subject-specific longitudinal data arrays
# These will be used in the model to avoid dynamic indexing issues
max_time_points <- max(age_landmarks_per_subj_vec)
M_i_array <- matrix(NA, nrow = num_subj, ncol = max_time_points)
L_i_array <- matrix(NA, nrow = num_subj, ncol = max_time_points)
Z_i_array <- matrix(NA, nrow = num_subj, ncol = max_time_points)

# Fill the arrays using the position indices
pos_vec <- c(1, cumsum(age_landmarks_per_subj_vec) + 1)
pos_vec <- pos_vec[-length(pos_vec)]

for (i in 1:num_subj) {
  n_time_i <- age_landmarks_per_subj_vec[i]
  start_idx <- pos_vec[i]
  end_idx <- start_idx + n_time_i - 1
  
  M_i_array[i, 1:n_time_i] <- longitudinal_df$M[start_idx:end_idx]
  L_i_array[i, 1:n_time_i] <- longitudinal_df$L[start_idx:end_idx]
  Z_i_array[i, 1:n_time_i] <- longitudinal_df$Z[start_idx:end_idx]
}

num_eta_covariates = length(knots)




##################################################################################
############Data components for the Cox PH Model Poisson trick ###################

# Partition of B disjoint intervals
B = 20                                   # number of disjoint intervals
v_B = max(max(survival_df_wide$T_i, na.rm = TRUE), max(knots)) +2  
v_0 = min(min(survival_df_wide$T_i, na.rm = TRUE), min(knots)) -2  
v_b = seq(v_0, v_B, length.out = B+1)       # age partition into B disjoint intervals (need B+1 for B intervals)
v_b_diff_vec = diff(v_b)

# Define N[i,b]
N_ib = matrix(0, nrow = num_subj, ncol = B)                # matrix of size n by B
interval_indices = findInterval(survival_df_wide$T_i, v_b)

for (i in 1:num_subj) {
  if (survival_df_wide$delta_i[i] == 1 && interval_indices[i] <= B) {
    N_ib[i, interval_indices[i]] = 1
  }
}

# Convert the matrix to a dataframe
N_ib = as.data.frame(N_ib)             # dataframe of dim n by B
head(N_ib)




# Define H[i,b]
H_ib =  matrix(0, nrow = num_subj, ncol = B)                # matrix of size n by B
interval_diffs = diff(v_b)

for (b in 1:B) {
  H_ib[, b] = ifelse(survival_df_wide$T_i > v_b[b + 1],
                     interval_diffs[b],
                     ifelse(survival_df_wide$T_i >= v_b[b] & 
                              survival_df_wide$T_i < v_b[b + 1],
                            survival_df_wide$T_i - v_b[b],
                            0))
}

# Convert the matrix to a dataframe
H_ib =  as.data.frame(H_ib)
head(H_ib)



##################################################################################
###### Fit simple linear regression to center the base distribution parameters ###


#-----------------------------Fit Cox Model for survival outcome---------------

library("survival")
library("survminer")


fit_CoxPH_model = function(surv_outcome_df_wide, all_Covs_df_wide){
  num_subjects = nrow(all_Covs_df_wide)
  fit_CoxPH = coxph(Surv(surv_outcome_df_wide$T_i, surv_outcome_df_wide$delta_i)
                    ~., data = all_Covs_df_wide)
  mu_beta = as.numeric(coef(fit_CoxPH))
  
  sig_sq_beta = as.numeric(diag(vcov(fit_CoxPH)))
  sig_sq_beta = (num_subjects/5)* sig_sq_beta
  
  return_list = list(Coeff = mu_beta, Sig_sq_coeff = sig_sq_beta)
  return(return_list)
  
  
}



fit_linear_reg = function(output_vec_long, 
                          L0_data_long,
                          Bi_stacked_mat,
                          num_subjects){
  
  num_theta_covariates = ncol(L0_data_long)        # number of L0s +1 (intercept)
  design_mat = cbind(L0_data_long[, 2:num_theta_covariates],Bi_stacked_mat)
  lin_ref_fit = lm(output_vec_long ~ ., data = design_mat)
  # Maximum likelihood estimates (MLEs) 
  mu_theta = as.numeric(coef(lin_ref_fit)[1:num_theta_covariates])
  mu_eta = as.numeric(coef(lin_ref_fit)[-(1:num_theta_covariates)])
  # Asymptotic variances 
  sig_sq_theta = (num_subjects/5)* (as.numeric(diag(vcov(lin_ref_fit)))[1:num_theta_covariates])
  sig_sq_eta =  (num_subjects/5)* (as.numeric(diag(vcov(lin_ref_fit)))[-(1:num_theta_covariates)])
  
  # sigma_hat Y ~ L0
  sigma_sq_hat =  (summary(lin_ref_fit)$sigma)^2
  return_list = list(Coeff_theta = mu_theta, Sig_sq_coeff_theta = sig_sq_theta,
                     Coeff_eta = mu_eta, Sig_sq_coeff_eta = sig_sq_eta,
                     Sigma_sq_hat = sigma_sq_hat)
  return(return_list)
}


fit_logistic_reg = function(output_vec_long, 
                            L0_data_long,
                            Bi_stacked_mat,
                            num_subjects){
  
  num_theta_covariates = ncol(L0_data_long)        # number of L0s +1 (intercept)
  design_mat = cbind(L0_data_long[, 2:num_theta_covariates],Bi_stacked_mat)
  logistic_ref_fit = glm(output_vec_long ~ ., data = design_mat,
                         family = binomial(link = "probit"))
  # Maximum likelihood estimates (MLEs) 
  mu_theta = as.numeric(coef(logistic_ref_fit)[1:num_theta_covariates])
  mu_eta = as.numeric(coef(logistic_ref_fit)[-(1:num_theta_covariates)])
  # Asymptotic variances 
  sig_sq_theta = (num_subjects/5)* (as.numeric(diag(vcov(logistic_ref_fit)))
                                    [1:num_theta_covariates])
  sig_sq_eta =  (num_subjects/5)* (as.numeric(diag(vcov(logistic_ref_fit)))
                                   [-(1:num_theta_covariates)])
  
  
  return_list = list(Coeff_theta = mu_theta, Sig_sq_coeff_theta = sig_sq_theta,
                     Coeff_eta = mu_eta, Sig_sq_coeff_eta = sig_sq_eta)
  return(return_list)
}








# Fit Cox PH T_i ~ L0
#-------------------------------------------------------------------------------------------------------------
#coxPH_TivL0 = fit_CoxPH_model(survival_df_wide, L0_df_wide)


coxPH_TivAllCovs = fit_CoxPH_model(survival_df_wide, Ti_reg_design_mat)




# Fit multiple linear regression M_t ~ L0
#-------------------------------------------------------------------------------------------------------------





lin_reg_MvL0 = fit_linear_reg(longitudinal_df$M, L0_df_long, Bi_stacked_matrix, num_subj)



longitudinal_data_wide_Mt = data.frame(Mt_1 = longitudinal_df_wide$M_1,
                                       Mt_2 = longitudinal_df_wide$M_2,
                                       Mt_3 = longitudinal_df_wide$M_3,
                                       Mt_4 = longitudinal_df_wide$M_4,
                                       Mt_5 = longitudinal_df_wide$M_5)


head(longitudinal_data_wide_Mt)




# Fit logistic regression L_t ~ L0
#-------------------------------------------------------------------------------------------------------------
logistic_reg_LvL0 = fit_logistic_reg(longitudinal_df$L, L0_df_long, Bi_stacked_matrix, num_subj)




longitudinal_data_wide_Lt = data.frame(Lt_1 = longitudinal_df_wide$L_1,
                                       Lt_2 = longitudinal_df_wide$L_2,
                                       Lt_3 = longitudinal_df_wide$L_3,
                                       Lt_4 = longitudinal_df_wide$L_4,
                                       Lt_5 = longitudinal_df_wide$L_5)


head(longitudinal_data_wide_Lt)


# Fit logistic regression Z_t ~ L0
#-------------------------------------------------------------------------------------------------------------
logistic_reg_ZvL0 = fit_logistic_reg(longitudinal_df$Z, L0_df_long, Bi_stacked_matrix, num_subj)


longitudinal_data_wide_Zt = data.frame(Zt_1 = longitudinal_df_wide$Z_1,
                                       Zt_2 = longitudinal_df_wide$Z_2,
                                       Zt_3 = longitudinal_df_wide$Z_3,
                                       Zt_4 = longitudinal_df_wide$Z_4,
                                       Zt_5 = longitudinal_df_wide$Z_5)


head(longitudinal_data_wide_Zt)




# vector of size num_beta_T 
coxPH_coeff_Ti = unlist(coxPH_TivAllCovs[1])
coxPH_sig_sq_Ti = unlist(coxPH_TivAllCovs[2])


# pass as data to center coefficients for Mt
mle_coeff_theta_Mt =  as.numeric(unlist(lin_reg_MvL0[1]))

mle_sig_sq_theta_Mt = as.numeric(unlist(lin_reg_MvL0[2]))

mle_coeff_eta_Mt =  as.numeric(unlist(lin_reg_MvL0[3]))

mle_sig_sq_eta_Mt = as.numeric(unlist(lin_reg_MvL0[4]))

sigma_sq_hat_Mt = as.numeric(unlist(lin_reg_MvL0[5]))



# pass as data to center coefficients for Lt
mle_coeff_theta_Lt =  as.numeric(unlist(logistic_reg_LvL0[1]))

mle_sig_sq_theta_Lt = as.numeric(unlist(logistic_reg_LvL0[2]))

mle_coeff_eta_Lt =  as.numeric(unlist(logistic_reg_LvL0[3]))

mle_sig_sq_eta_Lt = as.numeric(unlist(logistic_reg_LvL0[4]))




# pass as data to center coefficients for Zt
mle_coeff_theta_Zt =  as.numeric(unlist(logistic_reg_ZvL0[1]))

mle_sig_sq_theta_Zt = as.numeric(unlist(logistic_reg_ZvL0[2]))

mle_coeff_eta_Zt =  as.numeric(unlist(logistic_reg_ZvL0[3]))

mle_sig_sq_eta_Zt = as.numeric(unlist(logistic_reg_ZvL0[4]))


#-------------------------------------------------------------------------------------------------------------
#-------------------------------------------------------------------------------------------------------------
num_Bin_L0 = 1
num_Cont_L0 = 3  # Miss1: BMI, BMI_sq, BMI_SEX

# sample frequency of each Binary column of L0_df_wide
#pr_theta_Bin_L0 = colMeans(L0_df_wide[,2:(num_Bin_L0+1)], na.rm = TRUE)
pr_theta_Bin_L0 = mean(L0_df_wide[,2], na.rm = TRUE)


# sample means of each Continuous column of L0_df_wide
# Miss1: cols 3:5 = BMI, BMI_sq, BMI_SEX (after ID removal at line 223)
mu_theta_L0 = as.numeric(colMeans(L0_df_wide[,(1+num_Bin_L0+1):ncol(L0_df_wide)], na.rm = TRUE))

# sample variances of each Continuous column of L0_df_wide
sig_sq_theta_L0 = as.numeric(apply(L0_df_wide[,(1+num_Bin_L0+1):ncol(L0_df_wide)], 2, var, na.rm = TRUE))







##################################################################################
########################### Nimble Model #########################################

# ============================================================================
# OPTIMIZATION 4: Enable compiler optimizations
# ============================================================================
nimbleOptions(buildInterfacesForCompiledNestedNimbleFunctions = TRUE)
nimbleOptions(enableDerivs = TRUE)  # Enable automatic differentiation if available

#Record model sum-posterior-log-density

sumLogPostDens <- nimbleFunction(
  name = 'sumLogPostDens',
  contains = sampler_BASE,
  setup = function(model, mvSaved, target, control) {
    stochNodes <- setdiff(model$getNodeNames(stochOnly = TRUE), target)
  },
  run = function() {
    model[[target]] <<- model$getLogProb(stochNodes)
  },
  methods = list( reset = function() {} )
)



code_DG <- nimbleCode({
  logDens ~ dnorm(0, 1)    ## this distribution does not matter: only need to compute model sum-posterior-log-density

  
  # component probabilities
  pi_r[1:N] ~ ddirch(dir_alpha[1:N])
  
  # Atoms from the parameter base distributions
  for(i in 1:N){ #loop over outer cluster 
    # outer cluster parameters
    for(l in 1:num_betaT){
      beta_Ti[i,l]~ dnorm(mean = mu_betaT_prior[l], sd = sqrt(sigSq_betaT_prior[l]))
    }
    for(b in 1:(B-1)){
      lambda_b[i,b] ~ dgamma(shape = v_b_diff_vec[b] * lambda_star * w_b,
                             rate = v_b_diff_vec[b]* w_b)
    }
    lambda_b[i,B] ~ dgamma(shape = lambda_star * w_b, rate = w_b)
    
    
      ## baseline confounders paramters (each param a N*M matrix)
      
    for(k in 1: num_cont_L0){
        ### var param of continuous L0 (array sigma_sq_Cont_L0i)
        sigma_sq_Cont_L0i[i,k] ~ dinvgamma(shape = 3, scale = 2*sigSq_contL0_prior[k])
        ### mean param of continuous L0 (array mu_Cont_L0i) 
        mu_Cont_L0i[i,k] ~ dnorm(mean = mu_contL0_prior[k],
                                   sd = sqrt(sigSq_contL0_prior[k]))
    }
      for(k in 1:num_bin_L0){
        ### probability param of binary L0 (array pr_Bin_L0i) 
        pr_Bin_L0i[i,k] ~ dbeta(1, 1)
      }
      
      ### var param for mediator
      sigma_sq_M_t[i] ~ dinvgamma(shape = 3, scale = 2*sigma_sq_hat_M_t)
      
      
      for(k in 1:K){ #loop over baseline confounders
        
        ## treatment assignment mean parameters
        theta_Z_t[i,k] ~ dnorm(mean = mu_theta_Zt_prior[k],
                                 sd = sqrt(sigSq_theta_Zt_prior[k]))
        ## confounder mean parameters
        theta_L_t[i,k] ~ dnorm(mean = mu_theta_Lt_prior[k],
                                 sd = sqrt(sigSq_theta_Lt_prior[k]))
        
        ## mediator mean parameters
        theta_M_t[i,k] ~ dnorm(mean = mu_theta_Mt_prior[k],
                                 sd = sqrt(sigSq_theta_Mt_prior[k]))
        
        
        
      }
      
      for(k in 1:num_knots){
        ## treatment assignment spline parameters
        eta_Z_t[i,k] ~ dnorm(mean = mu_eta_Zt_prior[k],
                               sd = sqrt(sigSq_eta_Zt_prior[k]))
        ## confounder spline parameters
        eta_L_t[i,k] ~ dnorm(mean = mu_eta_Lt_prior[k],
                               sd = sqrt(sigSq_eta_Lt_prior[k]))
        
        ## mediator spline parameters
        eta_M_t[i,k] ~ dnorm(mean = mu_eta_Mt_prior[k],
                               sd = sqrt(sigSq_eta_Mt_prior[k]))
      }
      
    
  }
  
  # random intercept variance — REMOVED for no-random-intercepts version
  
  
  
  
  # likelihood
  for(i in 1:n) {
    # component numbers for this subject
    comp_num_outer[i] ~ dcat(pi_r[1:N])
    
    # random intercepts — REMOVED for no-random-intercepts version
    
    # Extract subject-specific spline basis
    for (row in 1:age_landmarks_per_subj[i]) {
      for (col in 1:num_knots) {
        B_i[i, row, col] <- stacked_spline_basis_mat[pos[i] + row - 1, col]
      }
    }
    # Note: M_i, L_i, Z_i are now passed as data arrays directly (no assignment needed)
    # Likelihood for the survival outcome using Poisson trick
    # Cox model: lambda_i(t) = lambda_0(t) * exp(beta^T * X_i)
    # Piecewise constant baseline hazard across B intervals
    
    # Vectorized computation: compute exp(beta^T X_i) once
    exp_beta_X[i] <- exp(inprod(beta_Ti[comp_num_outer[i], 1:num_betaT],
                                Ti_reg_design_mat[i, 1:num_betaT]))
    
    for(b in 1:B){
      # Expected number of events in interval b for subject i
      Theta_ib[i, b] <- lambda_b[comp_num_outer[i], b] * exp_beta_X[i] * H_ib[i, b]
      
      # N_ib = 1 if subject i had event in interval b, 0 otherwise
      N_ib[i, b] ~ dpois(Theta_ib[i, b])
    }
    # baseline confounders
    ## continuous baseline confounder (4 at the moment)
    for(k in 1:num_cont_L0){
      L0_cont[i,k] ~ dnorm(mean = mu_Cont_L0i[comp_num_outer[i],k], 
                           sd = sqrt(sigma_sq_Cont_L0i[comp_num_outer[i],k]))
    }
    
    ## binary baseline confounder (4 at the moment)
    for(k in 1:num_bin_L0){
      L0_bin[i,k] ~ dbern(pr_Bin_L0i[comp_num_outer[i], k])
    }
    #L0_bin[i,1] ~ dbern(pr_Bin_L0i[comp_num_outer[i], 1]) 
    
    ## likelihood for the longitudinal data
    
    fixed_time_mu_M[i] <-  inprod(theta_M_t[comp_num_outer[i],  1:K],
                                  L0_mat[i, 1:K])
    fixed_time_mu_L[i] <- inprod(theta_L_t[comp_num_outer[i], 1:K],
                                 L0_mat[i, 1:K])
    fixed_time_mu_Z[i] <- inprod(theta_Z_t[comp_num_outer[i], 1:K],
                                 L0_mat[i, 1:K])
    #max_aij <- age_landmarks_per_subj[i]-1
    
    
    ###########################################################
    # Likelihood for the longitudinal variables M, L, Z
    ###########################################################
    # Now using subject-indexed arrays (M_i, L_i, Z_i) to avoid dynamic indexing
    
    for (row in 1:age_landmarks_per_subj[i]) {
      # Mediator M (continuous): Normal distribution
      # Inline computation avoids "multiple definitions" warning
      M_i[i, row] ~ dnorm(fixed_time_mu_M[i] +
                            inprod(eta_M_t[comp_num_outer[i],  1:num_knots],
                                   B_i[i, row, 1:num_knots]),
                          sd = sqrt(sigma_sq_M_t[comp_num_outer[i]]))
      
      # Confounder L (binary): Bernoulli distribution
      # Inline computation avoids "multiple definitions" warning
      L_i[i, row] ~ dbern(phi(fixed_time_mu_L[i] +
                                   inprod(eta_L_t[comp_num_outer[i],  1:num_knots],
                                          B_i[i, row, 1:num_knots])))
      
      # Exposure Z (binary): Bernoulli distribution
      # Inline computation avoids "multiple definitions" warning
      Z_i[i, row] ~ dbern(phi(fixed_time_mu_Z[i] +
                                   inprod(eta_Z_t[comp_num_outer[i],  1:num_knots],
                                          B_i[i, row, 1:num_knots])))
    }
    
  } 
  
  
})





num_outer_cluster_N_DG = 2 
pos_DG = c(1,cumsum(age_landmarks_per_subj_vec)+1)
pos_DG = pos_DG[-length(pos_DG)]




constants_DG <- list(n = num_subj,                      # number of subjects
                  #------------------------------------------------------------------
                  #-------------------Constants at the beta level--------------------
                  #------------------------------------------------------------------
                  N = num_outer_cluster_N_DG,           #num of beta level params for trunc approx
                  dir_alpha = rep(1,num_outer_cluster_N_DG),
                  #---------------------------Survival data--------------------------
                  B =  B,                            # num of disjoint time (age) intervals
                  lambda_star = 100,                 # tuning parameter for baseline hazard param prior
                  w_b = 1,                           # tuning parameter for baseline hazard param prior  
                  num_betaT = length(coxPH_coeff_Ti),# num of regression params in the PH model (no intercept) 
                  #------------------------------------------------------------------
                  K = ncol(L0_df_long),              # num of baseline confounders (at least one for the intercept)
                  num_bin_L0 = 1,                    # number of  binary baseline confounders
                  num_cont_L0 = 1,     # num of  cont baseline confounders
                  # ----------Spline data constants for longitudinal variables--------
                  age_landmarks_per_subj = age_landmarks_per_subj_vec,  # num of rows of each individual's spline basis matrix (vector of size n)
                  pos = pos_DG, # vector of starting position of each individual in B_i matrix
                  num_knots = num_eta_covariates
)


data_DG <- list(
  #----------------------- Data at the beta level------------------------------
  v_b_diff_vec= v_b_diff_vec,             # vector v_b+1 - v_b
  N_ib = N_ib,                            # n by B matrix for poisson trick
  H_ib = H_ib,                            # n by B matrix for poisson trick
  mu_betaT_prior= coxPH_coeff_Ti,         # vector of means for betaT base distributions
  sigSq_betaT_prior= coxPH_sig_sq_Ti,     #vector of variances for betaT base distns
  Ti_reg_design_mat = Ti_reg_design_mat,
  
  #----------------------- Data at the theta level------------------------------START HERE
  #rr = rep(1:num_outer_cluster_N, each = num_inner_cluster_M),
  #ss = rep(1:num_inner_cluster_M, num_outer_cluster_N),
  # data for baseline confounders
  
  L0_mat = L0_df_wide,                  # mat of fixed L0 (first col is unit vector)
  L0_bin = L0_df_wide[2:(num_Bin_L0+1)],               # 4 binary L0s 
  L0_cont = L0_df_wide[(1+num_Bin_L0+1):ncol(L0_df_wide)],            # matrix of 4 cont L0 
  #pr_binL0_prior = pr_theta_Bin_L0,
  mu_contL0_prior = mu_theta_L0,        # vector of means for continuous L0 base distns  
  sigSq_contL0_prior = sig_sq_theta_L0, # vector of variances for cont L0 base distns
  #-------------------Spline data for longitudinal variables-------------------
  # spline basis matrices stacked as one matrix
  stacked_spline_basis_mat = Bi_stacked_matrix, # matrix of dim num_data_points* num_knots
  
  # Subject-specific longitudinal data arrays (n x max_time_points)
  # Using these instead of stacked vectors to enable static indexing in Nimble
  M_i = M_i_array,  # Mediator data by subject
  L_i = L_i_array,  # Confounder data by subject
  Z_i = Z_i_array,  # Exposure data by subject
  
  #--------------------------------Mt priors-------------------------------------
  mu_theta_Mt_prior = mle_coeff_theta_Mt,     # vector of means for theta_Mt base distns: vector[K]
  sigSq_theta_Mt_prior = mle_sig_sq_theta_Mt, # vector[K]
  mu_eta_Mt_prior = mle_coeff_eta_Mt,         # vector of means for eta_Mt base distns: vector[num_knots]
  sigSq_eta_Mt_prior = mle_sig_sq_eta_Mt,     # vector[num_knots]
  sigma_sq_hat_M_t = sigma_sq_hat_Mt,
  
  #--------------------------------Lt priors-------------------------------------
  mu_theta_Lt_prior = mle_coeff_theta_Lt,     # vector of means for theta_Lt base distns: vector[K]
  sigSq_theta_Lt_prior = mle_sig_sq_theta_Lt, # vector[K]
  mu_eta_Lt_prior = mle_coeff_eta_Lt,         # vector of means for eta_Lt base distns: vector[num_knots]
  sigSq_eta_Lt_prior = mle_sig_sq_eta_Lt,     # vector[num_knots]
  
  #--------------------------------Zt priors-------------------------------------
  mu_theta_Zt_prior = mle_coeff_theta_Zt,     # vector of means for theta_Zt base distns: vector[K]
  sigSq_theta_Zt_prior = mle_sig_sq_theta_Zt, # vector[K]
  mu_eta_Zt_prior = mle_coeff_eta_Zt,         # vector of means for eta_Zt base distns: vector[num_knots]
  sigSq_eta_Zt_prior = mle_sig_sq_eta_Zt      # vector[num_knots]
  
  
)


#beta_Ti = matrix(rnorm(constants$N*constants$num_betaT, 0, 100),
#                                nrow = constants$N, ncol = constants$num_betaT)

inits_DG <- list(
  # outcome model parameters
  beta_Ti = matrix(0,
                   nrow = constants_DG$N, ncol = constants_DG$num_betaT),
  lambda_b = matrix(rgamma(constants_DG$N*constants_DG$B, constants_DG$lambda_star, 1),
                    nrow = constants_DG$N, ncol = constants_DG$B),
  Theta_ib = matrix(0.1, nrow = constants_DG$n, ncol = constants_DG$B),
  exp_beta_X = rep(1, constants_DG$n),


  # longitudinal mediator parameters M
  theta_M_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$K),
  eta_M_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$num_knots),
  sigma_sq_M_t = array(rinvgamma(constants_DG$N, 1, 1),
                       c(constants_DG$N)),
  fixed_time_mu_M = rep(0, constants_DG$n),


  # longitudinal confounder parameters
  theta_L_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$K),
  eta_L_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$num_knots),
  fixed_time_mu_L = rep(0, constants_DG$n),

  # treatment assignment parameters
  theta_Z_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$K),
  eta_Z_t = matrix(0,
                    nrow = constants_DG$N, ncol = constants_DG$num_knots),
  fixed_time_mu_Z = rep(0, constants_DG$n),

  # baseline covariates model parameters

  mu_Cont_L0i = matrix(rnorm(constants_DG$N * constants_DG$num_cont_L0, 0, 100),
                       nrow = constants_DG$N, ncol = constants_DG$num_cont_L0),
  sigma_sq_Cont_L0i = matrix(rinvgamma(constants_DG$N * constants_DG$num_cont_L0, 1, 1),
                             nrow = constants_DG$N, ncol = constants_DG$num_cont_L0),
  pr_Bin_L0i = matrix(0.5,
                      nrow = constants_DG$N, ncol = constants_DG$num_bin_L0),

  # Spline basis matrix for each subject (3D array: n x max_age_landmarks x num_knots)
  B_i = array(0, c(constants_DG$n, max(constants_DG$age_landmarks_per_subj), constants_DG$num_knots)),
  # EDPM parameters
  comp_num_outer = {
    # Initialize based on survival outcomes and baseline covariates
    km_outer <- kmeans(cbind(survival_df_wide$T_i, L0_df_wide[,-1]),
                       centers = min(constants_DG$N, constants_DG$n),
                       nstart = 10)
    km_outer$cluster
  }
)


ContEDPLong_model_DG <- nimbleModel(code_DG, constants_DG, data_DG, inits_DG)  # model creation


compile_ContEDPLong_model_DG <- compileNimble(ContEDPLong_model_DG,
                                           showCompilerOutput = TRUE)  # model compilation

# MCMC configuration
config_MCMC_DG <- configureMCMC(ContEDPLong_model_DG,
                             useConjugacy = TRUE,
                             enableWAIC = TRUE,
                             onlySlice = FALSE,  # Allow more efficient samplers
                             monitors = c("beta_Ti", "lambda_b",
                                          "theta_M_t", "eta_M_t","sigma_sq_M_t",
                                          "theta_L_t","eta_L_t",
                                          "theta_Z_t", "eta_Z_t",
                                          "mu_Cont_L0i","sigma_sq_Cont_L0i",
                                          "pr_Bin_L0i",
                                          "pi_r",
                                          "logDens"))  # Thin monitoring of mixing weights



config_MCMC_DG$removeSamplers('logDens')   ## remove sampler assigned to 'logDens'
config_MCMC_DG$addSampler(target = 'logDens', type = 'sumLogPostDens')   ## add our custom sampler


# ============================================================================
# OPTIMIZATION 1: Block samplers for correlated parameters
# ============================================================================
# Sample spline coefficients (eta) jointly for each cluster
# This improves mixing when spline coefficients are correlated

for(i in 1:num_outer_cluster_N_DG){
  # Block sample eta_M_t for cluster i
  config_MCMC_DG$removeSamplers(paste0("eta_M_t[", i, ", 1:", num_eta_covariates, "]"))
  config_MCMC_DG$addSampler(target = paste0("eta_M_t[", i, ", 1:", num_eta_covariates, "]"),
                         type = "RW_block",
                         control = list(adaptive = TRUE, adaptInterval = 100))

  # Block sample eta_L_t for cluster i
  config_MCMC_DG$removeSamplers(paste0("eta_L_t[", i, ", 1:", num_eta_covariates, "]"))
  config_MCMC_DG$addSampler(target = paste0("eta_L_t[", i, ", 1:", num_eta_covariates, "]"),
                         type = "RW_block",
                         control = list(adaptive = TRUE, adaptInterval = 100))

  # Block sample eta_Z_t for cluster i
  config_MCMC_DG$removeSamplers(paste0("eta_Z_t[", i, ", 1:", num_eta_covariates, "]"))
  config_MCMC_DG$addSampler(target = paste0("eta_Z_t[", i, ", 1:", num_eta_covariates, "]"),
                         type = "RW_block",
                         control = list(adaptive = TRUE, adaptInterval = 100))
}

# Block sample beta_Ti coefficients for each outer cluster
for(i in 1:num_outer_cluster_N_DG){
  config_MCMC_DG$removeSamplers(paste0("beta_Ti[", i, ", 1:", length(coxPH_coeff_Ti), "]"))
  config_MCMC_DG$addSampler(target = paste0("beta_Ti[", i, ", 1:", length(coxPH_coeff_Ti), "]"),
                         type = "RW_block",
                         control = list(adaptive = TRUE, adaptInterval = 100))
}

# ============================================================================
# OPTIMIZATION 1.5: Slice samplers for variance parameters
# ============================================================================
# Variance parameters often have skewed posteriors
# Slice samplers are more robust than Random Walk MH and require no tuning

cat("Adding slice samplers for variance parameters...\n")

# Also add slice samplers for cluster-specific variance parameters
for(i in 1:num_outer_cluster_N_DG){
  # Mediator variance parameters (1D: indexed by cluster i only)
  config_MCMC_DG$removeSamplers(paste0("sigma_sq_M_t[", i, "]"))
  config_MCMC_DG$addSampler(target = paste0("sigma_sq_M_t[", i, "]"),
                         type = "slice")

  # Continuous baseline covariate variance parameters (2D: indexed by cluster i and covariate k)
  # Only BMI (k=1) is modeled as Normal in DG; BMI_sq and BMI_SEX are deterministic transforms
  for(k in 1:1){
    config_MCMC_DG$removeSamplers(paste0("sigma_sq_Cont_L0i[", i, ", ", k, "]"))
    config_MCMC_DG$addSampler(target = paste0("sigma_sq_Cont_L0i[", i, ", ", k, "]"),
                           type = "slice")
  }
}

cat("Slice samplers added successfully.\n")









mcmc_DG <- buildMCMC(config_MCMC_DG)
cmcmc_DG <- compileNimble(mcmc_DG, project = ContEDPLong_model_DG, showCompilerOutput = TRUE)

num_iter_DG = 12500;  num_burnin_DG = 10000; num_chains_DG= 4; num_thin_DG = 10



samples_allChains_DG <- runMCMC(cmcmc_DG, niter = num_iter_DG, nburnin = num_burnin_DG, nchains = num_chains_DG,
                             setSeed = TRUE, thin = num_thin_DG, WAIC = TRUE,
                             samplesAsCodaMCMC = TRUE)





#######################################################################################
######################################################################################
#######################################################################################





post_samples_data_generating_model_list <- samples_allChains_DG$samples   # list of nchains matrices

# Combine all chains into one dataframe (row-bind all chain matrices)
param_samples_data_generating_model_df <- as.data.frame(do.call(rbind, post_samples_data_generating_model_list))

# only keep the posterior means of the parameters
param_samples_data_generating_model <- as.data.frame(t(colMeans(param_samples_data_generating_model_df, 
                                                                na.rm = TRUE)))

colnames(param_samples_data_generating_model) <- colnames(param_samples_data_generating_model_df)


#######################################################################################
######################################################################################
#######################################################################################






#######################################################################################
####################Data generation####################################################
#######################################################################################
set.seed(run_ID)   #new seed for data generation
replicated_data_sample_size = 1500
zero_vec = rep(0,2)




####################Sample visit ages from ARIC using Bayesian Bootstrap########################
# Extract observed visit age sequences from ARIC (list of vectors, one per subject)
aric_visit_ages_list <- age_landmarks_list  # Already created earlier: split(ARIC_workdf$AGE, ARIC_workdf$ID_FINAL)
n_aric <- length(aric_visit_ages_list)

# Step 1: Draw Bayesian bootstrap weights from Dirichlet(1, ..., 1)
bayesian_bootstrap_weights <- as.numeric(rdirichlet(1, rep(1, n_aric)))

# Step 2: Sample ARIC subject indices for each simulated subject
sampled_aric_indices <- sample(1:n_aric,
                                size = replicated_data_sample_size,
                                replace = TRUE,
                                prob = bayesian_bootstrap_weights)

# Step 3: Assign visit age sequences to simulated subjects
simulated_visit_ages_list <- aric_visit_ages_list[sampled_aric_indices]
names(simulated_visit_ages_list) <- 1:replicated_data_sample_size

# Calculate number of visits per simulated subject
num_visits_per_subj_sim <- sapply(simulated_visit_ages_list, length)

# Create stacked spline basis matrices for simulated subjects
Bi_list_sim <- lapply(simulated_visit_ages_list, get_thinPlateSplines_basis, knots_vec = knots)
Bi_stacked_matrix_sim <- do.call(rbind, Bi_list_sim)

# Position vector for indexing into stacked matrix
pos_sim <- c(1, cumsum(num_visits_per_subj_sim) + 1)
pos_sim <- pos_sim[-length(pos_sim)]




####################Sample mixture category for each subject########################
# Extract posterior mean of mixture probabilities pi_r from DG model
pi_r_col_names <- grep("^pi_r\\[\\d+\\]$", colnames(param_samples_data_generating_model), value = TRUE)
pi_r_posterior_mean <- as.numeric(param_samples_data_generating_model[, pi_r_col_names])

# Sample mixture component for each simulated subject
comp_num_sim <- sample(1:num_outer_cluster_N_DG,
                       size = replicated_data_sample_size,
                       replace = TRUE,
                       prob = pi_r_posterior_mean)


####################Generate L0 from DG model########################
# Extract posterior means of L0 parameters from DG model
# Binary L0 (SEX): pr_Bin_L0i[comp, k] - probability parameter
# Continuous L0 (BMI): mu_Cont_L0i[comp, k] - mean, sigma_sq_Cont_L0i[comp, k] - variance

intercept_vec <- rep(1, replicated_data_sample_size)

# Generate binary baseline confounder (SEX) using cluster-specific probabilities
sex_vec <- numeric(replicated_data_sample_size)
for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]
  pr_bin_col <- paste0("pr_Bin_L0i[", comp, ", 1]")
  pr_bin_posterior_mean <- param_samples_data_generating_model[[pr_bin_col]]
  sex_vec[i] <- rbinom(1, size = 1, prob = pr_bin_posterior_mean)
}

# Generate continuous baseline confounder (BMI) using cluster-specific mean and variance
baseline_BMI_vec <- numeric(replicated_data_sample_size)
for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]
  mu_cont_col <- paste0("mu_Cont_L0i[", comp, ", 1]")
  sigma_sq_cont_col <- paste0("sigma_sq_Cont_L0i[", comp, ", 1]")
  mu_posterior_mean <- param_samples_data_generating_model[[mu_cont_col]]
  sigma_sq_posterior_mean <- param_samples_data_generating_model[[sigma_sq_cont_col]]
  baseline_BMI_vec[i] <- rnorm(1, mean = mu_posterior_mean, sd = sqrt(sigma_sq_posterior_mean))
}

replicated_df <- data.frame(Intercept = intercept_vec, SEX = sex_vec, BMI = baseline_BMI_vec)

# Miss1: Compute standardized BMI, then add quadratic and interaction columns deterministically
BMI_std_vec <- (baseline_BMI_vec - mean_BMI_ARIC) / sd_BMI_ARIC
replicated_df$BMI_sq <- BMI_std_vec^2
replicated_df$BMI_SEX <- BMI_std_vec * sex_vec


####################################Generate Z(a_{ij}) at all visit ages using the DG model#####################################
# Z_i[i, row] ~ dbern(ilogit(fixed_time_mu_Z[i] + inprod(eta_Z_t[comp, 1:num_knots], B_i[i, row, 1:num_knots])))
# fixed_time_mu_Z[i] = inprod(theta_Z_t[comp, 1:K], L0_mat[i, 1:K]) + bi_Z[i]

# Extract posterior means of Z parameters
# theta_Z_t: cluster-specific fixed effects on L0 (N x K matrix)
# eta_Z_t: cluster-specific spline coefficients (N x num_knots matrix)
# bi_Z_sig_sq: random intercept variance

# Get posterior means for theta_Z_t (fixed effects)
theta_Z_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = ncol(replicated_df))
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:ncol(replicated_df)) {
    col_name <- paste0("theta_Z_t[", comp, ", ", k, "]")
    theta_Z_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Miss1: theta_Z_t NOT overridden — treatment model remains correctly specified
# Quadratic/interaction misspecification is applied only to L, M, and survival models

# Get posterior means for eta_Z_t (spline coefficients)
eta_Z_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = num_eta_covariates)
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:num_eta_covariates) {
    col_name <- paste0("eta_Z_t[", comp, ", ", k, "]")
    eta_Z_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Create Z_i array to store simulated Z values (n x max_visits)
max_visits_sim <- max(num_visits_per_subj_sim)
Z_i_sim <- matrix(NA, nrow = replicated_data_sample_size, ncol = max_visits_sim)

# Generate Z at each visit for each subject
for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]
  L0_i <- as.numeric(replicated_df[i, ])  # L0 vector for subject i (Intercept, SEX, BMI)
  n_visits_i <- num_visits_per_subj_sim[i]

  # Fixed part: theta_Z_t[comp, ] %*% L0_i
  fixed_time_mu_Z_i <- sum(theta_Z_t_posterior[comp, ] * L0_i)

  # Get spline basis for this subject
  B_i_mat <- Bi_list_sim[[i]]  # n_visits_i x num_knots matrix

  for (j in 1:n_visits_i) {
    # Spline part: eta_Z_t[comp, ] %*% B_i[j, ]
    spline_part <- sum(eta_Z_t_posterior[comp, ] * B_i_mat[j, ])

    # Linear predictor
    linear_pred_Z <- fixed_time_mu_Z_i + spline_part

    # Probability via inverse logit
    prob_Z <- pnorm(linear_pred_Z)

    # Sample Z
    Z_i_sim[i, j] <- rbinom(1, size = 1, prob = prob_Z)
  }
}



####################################Generate L(a_{ij}) at all visit ages using the DG model#####################################
# L_i[i, row] ~ dbern(ilogit(fixed_time_mu_L[i] + inprod(eta_L_t[comp, 1:num_knots], B_i[i, row, 1:num_knots])))
# fixed_time_mu_L[i] = inprod(theta_L_t[comp, 1:K], L0_mat[i, 1:K]) + bi_L[i]

# Get posterior means for theta_L_t (fixed effects)
theta_L_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = ncol(replicated_df))
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:ncol(replicated_df)) {
    col_name <- paste0("theta_L_t[", comp, ", ", k, "]")
    theta_L_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Miss1: Override quadratic/interaction coefficients with fixed misspecification values
for (comp in 1:num_outer_cluster_N_DG) {
  theta_L_t_posterior[comp, 4] <- -0.3  # BMI_sq
  theta_L_t_posterior[comp, 5] <- 0.5   # BMI_SEX
}

# Get posterior means for eta_L_t (spline coefficients)
eta_L_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = num_eta_covariates)
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:num_eta_covariates) {
    col_name <- paste0("eta_L_t[", comp, ", ", k, "]")
    eta_L_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Create L_i array to store simulated L values (n x max_visits)
L_i_sim <- matrix(NA, nrow = replicated_data_sample_size, ncol = max_visits_sim)

# Generate L at each visit for each subject
for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]
  L0_i <- as.numeric(replicated_df[i, ])  # L0 vector for subject i
  n_visits_i <- num_visits_per_subj_sim[i]

  # Fixed part: theta_L_t[comp, ] %*% L0_i
  fixed_time_mu_L_i <- sum(theta_L_t_posterior[comp, ] * L0_i)

  # Get spline basis for this subject
  B_i_mat <- Bi_list_sim[[i]]

  for (j in 1:n_visits_i) {
    # Spline part: eta_L_t[comp, ] %*% B_i[j, ]
    spline_part <- sum(eta_L_t_posterior[comp, ] * B_i_mat[j, ])

    # Linear predictor
    linear_pred_L <- fixed_time_mu_L_i + spline_part

    # Probability via inverse logit
    prob_L <- pnorm(linear_pred_L)

    # Sample L
    L_i_sim[i, j] <- rbinom(1, size = 1, prob = prob_L)
  }
}






####################Generate M(a_{ij}) at all visit ages using the DG model#####################################
# M_i[i, row] ~ dnorm(fixed_time_mu_M[i] + inprod(eta_M_t[comp, 1:num_knots], B_i[i, row, 1:num_knots]), sd = sqrt(sigma_sq_M_t[comp]))
# fixed_time_mu_M[i] = inprod(theta_M_t[comp, 1:K], L0_mat[i, 1:K]) + bi_M[i]

# Get posterior means for theta_M_t (fixed effects)
theta_M_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = ncol(replicated_df))
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:ncol(replicated_df)) {
    col_name <- paste0("theta_M_t[", comp, ", ", k, "]")
    theta_M_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Miss1: Override quadratic/interaction coefficients with fixed misspecification values
for (comp in 1:num_outer_cluster_N_DG) {
  theta_M_t_posterior[comp, 4] <- -0.3  # BMI_sq
  theta_M_t_posterior[comp, 5] <- 0.5   # BMI_SEX
}

# Get posterior means for eta_M_t (spline coefficients)
eta_M_t_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = num_eta_covariates)
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:num_eta_covariates) {
    col_name <- paste0("eta_M_t[", comp, ", ", k, "]")
    eta_M_t_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Get posterior means for sigma_sq_M_t (cluster-specific variance)
sigma_sq_M_t_posterior <- numeric(num_outer_cluster_N_DG)
for (comp in 1:num_outer_cluster_N_DG) {
  col_name <- paste0("sigma_sq_M_t[", comp, "]")
  sigma_sq_M_t_posterior[comp] <- param_samples_data_generating_model[[col_name]]
}

# Create M_i array to store simulated M values (n x max_visits)
M_i_sim <- matrix(NA, nrow = replicated_data_sample_size, ncol = max_visits_sim)

# Generate M at each visit for each subject
for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]
  L0_i <- as.numeric(replicated_df[i, ])  # L0 vector for subject i
  n_visits_i <- num_visits_per_subj_sim[i]

  # Fixed part: theta_M_t[comp, ] %*% L0_i
  fixed_time_mu_M_i <- sum(theta_M_t_posterior[comp, ] * L0_i)

  # Get spline basis for this subject
  B_i_mat <- Bi_list_sim[[i]]

  # Cluster-specific variance
  sigma_sq_M_comp <- sigma_sq_M_t_posterior[comp]

  for (j in 1:n_visits_i) {
    # Spline part: eta_M_t[comp, ] %*% B_i[j, ]
    spline_part <- sum(eta_M_t_posterior[comp, ] * B_i_mat[j, ])

    # Mean of M
    mean_M <- fixed_time_mu_M_i + spline_part

    # Sample M from Normal distribution
    M_i_sim[i, j] <- rnorm(1, mean = mean_M, sd = sqrt(sigma_sq_M_comp))
  }
}







####################Generate (T_i, \delta_i) for each subject using DG model####################################################
# Cox model with piecewise constant baseline hazard using Poisson trick
# hazard: lambda_i(t) = lambda_b[comp, b] * exp(beta_Ti[comp, ] %*% X_i)
# where X_i = Ti_reg_design_mat[i, ] (baseline covariates excluding intercept)

# Get posterior means for beta_Ti (Cox regression coefficients)
# Note: Ti_reg_design_mat in original model is L0_df_wide[-1] (L0 without intercept)
num_betaT_sim <- ncol(replicated_df) - 1  # excluding intercept
beta_Ti_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = num_betaT_sim)
for (comp in 1:num_outer_cluster_N_DG) {
  for (k in 1:num_betaT_sim) {
    col_name <- paste0("beta_Ti[", comp, ", ", k, "]")
    beta_Ti_posterior[comp, k] <- param_samples_data_generating_model[[col_name]]
  }
}

# Miss1: Override quadratic/interaction coefficients for Cox model
# (no intercept: SEX=1, BMI=2, BMI_sq=3, BMI_SEX=4)
for (comp in 1:num_outer_cluster_N_DG) {
  beta_Ti_posterior[comp, 3] <- -0.3  # BMI_sq
  beta_Ti_posterior[comp, 4] <- 0.5   # BMI_SEX
}

# Get posterior means for lambda_b (piecewise baseline hazard)
lambda_b_posterior <- matrix(NA, nrow = num_outer_cluster_N_DG, ncol = B)
for (comp in 1:num_outer_cluster_N_DG) {
  for (b in 1:B) {
    col_name <- paste0("lambda_b[", comp, ", ", b, "]")
    lambda_b_posterior[comp, b] <- param_samples_data_generating_model[[col_name]]
  }
}

# Generate survival times using inverse CDF method with piecewise constant hazard
T_i_sim <- numeric(replicated_data_sample_size)
delta_i_sim <- numeric(replicated_data_sample_size)

# Use the same age partition as the original model
# v_b is the partition: v_0 < v_1 < ... < v_B

for (i in 1:replicated_data_sample_size) {
  comp <- comp_num_sim[i]

  # Covariates for Cox model (L0 without intercept: SEX, BMI)
  X_i <- as.numeric(replicated_df[i, -1])  # exclude intercept

  # exp(beta^T X_i)

  exp_beta_X_i <- exp(sum(beta_Ti_posterior[comp, ] * X_i))

  # Cumulative hazard function: H(t) = sum over intervals of lambda_b * exp_beta_X * (time in interval)
  # Generate uniform random variable for inverse CDF
  U <- runif(1)

  # Find survival time by inverting the survival function S(t) = exp(-H(t))
  # We need to find t such that S(t) = U, i.e., H(t) = -log(U)
  target_cum_hazard <- -log(U)

  cum_hazard <- 0
  T_i_found <- FALSE

  for (b in 1:B) {
    # Hazard rate in interval b
    hazard_rate_b <- lambda_b_posterior[comp, b] * exp_beta_X_i

    # Width of interval b
    interval_width <- v_b_diff_vec[b]

    # Cumulative hazard contribution from this interval
    cum_hazard_b <- hazard_rate_b * interval_width

    if (cum_hazard + cum_hazard_b >= target_cum_hazard) {
      # Event occurs in this interval
      # Time within interval: solve cum_hazard + hazard_rate_b * t_within = target_cum_hazard
      t_within <- (target_cum_hazard - cum_hazard) / hazard_rate_b
      T_i_sim[i] <- v_b[b] + t_within
      delta_i_sim[i] <- 1  # Event occurred
      T_i_found <- TRUE
      break
    }

    cum_hazard <- cum_hazard + cum_hazard_b
  }

  # If event didn't occur by end of follow-up, censor at v_B
  if (!T_i_found) {
    T_i_sim[i] <- v_b[B + 1]  # v_B (end of last interval)
    delta_i_sim[i] <- 0  # Censored
  }
}

# Store survival data
survival_df_sim <- data.frame(T_i = T_i_sim, delta_i = delta_i_sim)


####################Create replicated datasets in long and wide formats######################

# Create replicated_df_long (mimics ARIC_workdf)
# Columns: ID_FINAL, AGE, SEX, BMI, Z, L, M, T_i, delta_i

# Build long format by stacking visits for each subject
replicated_df_long <- data.frame()

for (i in 1:replicated_data_sample_size) {
  n_visits_i <- num_visits_per_subj_sim[i]
  visit_ages_i <- simulated_visit_ages_list[[i]]

  # Create rows for each visit
  for (j in 1:n_visits_i) {
    row_ij <- data.frame(
      ID_FINAL = i,
      AGE = visit_ages_i[j],
      SEX = replicated_df$SEX[i],
      BMI = replicated_df$BMI[i],
      Z = Z_i_sim[i, j],
      L = L_i_sim[i, j],
      M = M_i_sim[i, j],
      T_i = T_i_sim[i],
      delta_i = delta_i_sim[i]
    )
    replicated_df_long <- rbind(replicated_df_long, row_ij)
  }
}

# Create replicated_df_wide (mimics ARIC_workdf_wide)
# Columns: ID_FINAL, SEX, BMI, Z_1, Z_2, ..., L_1, L_2, ..., M_1, M_2, ..., T_i, delta_i

# Determine maximum number of visits for wide format column naming
max_visits_wide <- max(num_visits_per_subj_sim)

# Initialize wide dataframe with ID and baseline covariates
replicated_df_wide <- data.frame(
  ID_FINAL = 1:replicated_data_sample_size,
  SEX = replicated_df$SEX,
  BMI = replicated_df$BMI
)

# Add Z columns (Z_1, Z_2, ..., Z_max_visits)
for (j in 1:max_visits_wide) {
  col_name <- paste0("Z_", j)
  replicated_df_wide[[col_name]] <- Z_i_sim[, j]
}

# Add L columns (L_1, L_2, ..., L_max_visits)
for (j in 1:max_visits_wide) {
  col_name <- paste0("L_", j)
  replicated_df_wide[[col_name]] <- L_i_sim[, j]
}

# Add M columns (M_1, M_2, ..., M_max_visits)
for (j in 1:max_visits_wide) {
  col_name <- paste0("M_", j)
  replicated_df_wide[[col_name]] <- M_i_sim[, j]
}

# Add survival outcomes
replicated_df_wide$T_i <- T_i_sim
replicated_df_wide$delta_i <- delta_i_sim

# Add number of visits per subject (useful for analysis)
replicated_df_wide$num_visits <- num_visits_per_subj_sim









#######################################################################################
######################################################################################
#######################################################################################



















#######################################################################################
######Fit EDPM model on generated data using the same Nimble code###########
#######################################################################################



#######################################################################################
# Pre-processing steps for the replicated dataset
#######################################################################################

# Define number of subjects in replicated data
num_subj_fit <- replicated_data_sample_size

# L0 dataframes for replicated data (long and wide formats)
# Long format: one row per visit (with repeated L0 values)
L0_df_long_fit <- data.frame(
  intercept = rep(1, nrow(replicated_df_long)),
  SEX = replicated_df_long$SEX,
  BMI = replicated_df_long$BMI
)

# Wide format: one row per subject
L0_df_wide_fit <- data.frame(
  intercept = rep(1, num_subj_fit),
  SEX = replicated_df_wide$SEX,
  BMI = replicated_df_wide$BMI
)

# Ti regression design matrix (L0 without intercept for Cox model)
Ti_reg_design_mat_fit <- L0_df_wide_fit[, -1]  # exclude intercept

# Survival dataframe for replicated data
survival_df_wide_fit <- data.frame(
  T_i = replicated_df_wide$T_i,
  delta_i = replicated_df_wide$delta_i
)

# Longitudinal data in long format
longitudinal_df_fit <- data.frame(
  Z = replicated_df_long$Z,
  L = replicated_df_long$L,
  M = replicated_df_long$M
)

#######################################################################################
# Spline basis matrices for replicated data (already computed during data generation)
#######################################################################################
# Use: Bi_list_sim, Bi_stacked_matrix_sim, num_visits_per_subj_sim, pos_sim

age_landmarks_per_subj_vec_fit <- num_visits_per_subj_sim
Bi_stacked_matrix_fit <- Bi_stacked_matrix_sim
pos_fit <- pos_sim
num_eta_covariates_fit <- num_eta_covariates  # same number of knots

#######################################################################################
# Data components for the Cox PH Model Poisson trick (replicated data)
#######################################################################################

# Use the same partition as original (v_b, v_b_diff_vec already defined)
# But recompute N_ib and H_ib for replicated data

# Define N[i,b] for replicated data
N_ib_fit <- matrix(0, nrow = num_subj_fit, ncol = B)
interval_indices_fit <- findInterval(survival_df_wide_fit$T_i, v_b)

for (i in 1:num_subj_fit) {
  if (survival_df_wide_fit$delta_i[i] == 1 && interval_indices_fit[i] <= B) {
    N_ib_fit[i, interval_indices_fit[i]] <- 1
  }
}
N_ib_fit <- as.data.frame(N_ib_fit)

# Define H[i,b] for replicated data
H_ib_fit <- matrix(0, nrow = num_subj_fit, ncol = B)
for (b_idx in 1:B) {
  H_ib_fit[, b_idx] <- ifelse(survival_df_wide_fit$T_i > v_b[b_idx + 1],
                               v_b_diff_vec[b_idx],
                               ifelse(survival_df_wide_fit$T_i >= v_b[b_idx] &
                                        survival_df_wide_fit$T_i < v_b[b_idx + 1],
                                      survival_df_wide_fit$T_i - v_b[b_idx],
                                      0))
}
H_ib_fit <- as.data.frame(H_ib_fit)

#######################################################################################
# Fit regression models to center the base distribution parameters (replicated data)
#######################################################################################

# Fit Cox PH model: T_i ~ L0 (without intercept)
coxPH_fit <- fit_CoxPH_model(survival_df_wide_fit, Ti_reg_design_mat_fit)
coxPH_coeff_Ti_fit <- unlist(coxPH_fit[1])
coxPH_sig_sq_Ti_fit <- unlist(coxPH_fit[2])

# Fit linear regression: M ~ L0 + splines
lin_reg_M_fit <- fit_linear_reg(longitudinal_df_fit$M, L0_df_long_fit, Bi_stacked_matrix_fit, num_subj_fit)
mle_coeff_theta_Mt_fit <- as.numeric(unlist(lin_reg_M_fit[1]))
mle_sig_sq_theta_Mt_fit <- as.numeric(unlist(lin_reg_M_fit[2]))
mle_coeff_eta_Mt_fit <- as.numeric(unlist(lin_reg_M_fit[3]))
mle_sig_sq_eta_Mt_fit <- as.numeric(unlist(lin_reg_M_fit[4]))
sigma_sq_hat_Mt_fit <- as.numeric(unlist(lin_reg_M_fit[5]))

# Fit logistic regression: L ~ L0 + splines
logistic_reg_L_fit <- fit_logistic_reg(longitudinal_df_fit$L, L0_df_long_fit, Bi_stacked_matrix_fit, num_subj_fit)
mle_coeff_theta_Lt_fit <- as.numeric(unlist(logistic_reg_L_fit[1]))
mle_sig_sq_theta_Lt_fit <- as.numeric(unlist(logistic_reg_L_fit[2]))
mle_coeff_eta_Lt_fit <- as.numeric(unlist(logistic_reg_L_fit[3]))
mle_sig_sq_eta_Lt_fit <- as.numeric(unlist(logistic_reg_L_fit[4]))

# Fit logistic regression: Z ~ L0 + splines
logistic_reg_Z_fit <- fit_logistic_reg(longitudinal_df_fit$Z, L0_df_long_fit, Bi_stacked_matrix_fit, num_subj_fit)
mle_coeff_theta_Zt_fit <- as.numeric(unlist(logistic_reg_Z_fit[1]))
mle_sig_sq_theta_Zt_fit <- as.numeric(unlist(logistic_reg_Z_fit[2]))
mle_coeff_eta_Zt_fit <- as.numeric(unlist(logistic_reg_Z_fit[3]))
mle_sig_sq_eta_Zt_fit <- as.numeric(unlist(logistic_reg_Z_fit[4]))

# L0 prior parameters for replicated data
num_Bin_L0_fit <- 1
num_Cont_L0_fit <- 1
mu_theta_L0_fit <- mean(L0_df_wide_fit[, 3], na.rm = TRUE)  # BMI mean
sig_sq_theta_L0_fit <- var(L0_df_wide_fit[, 3], na.rm = TRUE)  # BMI variance

#######################################################################################
# Create subject-specific longitudinal data arrays for Nimble (replicated data)
#######################################################################################
max_time_points_fit <- max(age_landmarks_per_subj_vec_fit)
M_i_array_fit <- matrix(NA, nrow = num_subj_fit, ncol = max_time_points_fit)
L_i_array_fit <- matrix(NA, nrow = num_subj_fit, ncol = max_time_points_fit)
Z_i_array_fit <- matrix(NA, nrow = num_subj_fit, ncol = max_time_points_fit)

# Fill arrays from simulated data (already in matrix form)
M_i_array_fit <- M_i_sim
L_i_array_fit <- L_i_sim
Z_i_array_fit <- Z_i_sim

#######################################################################################
# Define EDPM NIMBLE model code for the fitted model (no random intercepts)
#######################################################################################

code_EDPM_fit <- nimbleCode({
  logDens ~ dnorm(0, 1)    ## only need to compute model sum-posterior-log-density

  # stick breaks outer layer
  for(i in 1:(N-1)){
    breaks_r[i] ~ dbeta(1, alpha_bet)
  }
  breaks_r[N] <- 1
  ksi_r[1:N] <- stick_breaking(breaks_r[1:(N-1)])

  # stick breaks and component prob inner layer
  for(i in 1:N){
    alpha_thet[i] ~ dgamma(1, 1)
    for (j in 1:(M-1)){
      breaks_sr[i,j] ~ dbeta(1, alpha_thet[i])
    }
    breaks_sr[i,M] <- 1
    ksi_sr[i,1:M] <- stick_breaking(breaks_sr[i,1:(M-1)])
  }

  # Atoms from the parameter base distributions
  for(i in 1:N){
    # outer cluster parameters (survival)
    for(l in 1:num_betaT){
      beta_Ti[i,l] ~ dnorm(mean = mu_betaT_prior[l], sd = sqrt(sigSq_betaT_prior[l]))
    }
    for(b in 1:(B-1)){
      lambda_b[i,b] ~ dgamma(shape = v_b_diff_vec[b] * lambda_star * w_b,
                             rate = v_b_diff_vec[b] * w_b)
    }
    lambda_b[i,B] ~ dgamma(shape = lambda_star * w_b, rate = w_b)

    for(j in 1:M){
      # inner cluster parameters
      for(k in 1:num_cont_L0){
        sigma_sq_Cont_L0i[i,j,k] ~ dinvgamma(shape = 3, scale = 2*sigSq_contL0_prior[k])
        mu_Cont_L0i[i,j,k] ~ dnorm(mean = mu_contL0_prior[k],
                                   sd = sqrt(sigSq_contL0_prior[k]))
      }
      for(k in 1:num_bin_L0){
        pr_Bin_L0i[i,j,k] ~ dbeta(1, 1)
      }

      sigma_sq_M_t[i,j] ~ dinvgamma(shape = 3, scale = 2*sigma_sq_hat_M_t)

      for(k in 1:K){
        theta_Z_t[i,j,k] ~ dnorm(mean = mu_theta_Zt_prior[k],
                                 sd = sqrt(sigSq_theta_Zt_prior[k]))
        theta_L_t[i,j,k] ~ dnorm(mean = mu_theta_Lt_prior[k],
                                 sd = sqrt(sigSq_theta_Lt_prior[k]))
        theta_M_t[i,j,k] ~ dnorm(mean = mu_theta_Mt_prior[k],
                                 sd = sqrt(sigSq_theta_Mt_prior[k]))
      }

      for(k in 1:num_knots){
        eta_Z_t[i,j,k] ~ dnorm(mean = mu_eta_Zt_prior[k],
                               sd = sqrt(sigSq_eta_Zt_prior[k]))
        eta_L_t[i,j,k] ~ dnorm(mean = mu_eta_Lt_prior[k],
                               sd = sqrt(sigSq_eta_Lt_prior[k]))
        eta_M_t[i,j,k] ~ dnorm(mean = mu_eta_Mt_prior[k],
                               sd = sqrt(sigSq_eta_Mt_prior[k]))
      }
    }
  }

  # No random intercepts in this version

  # likelihood
  for(i in 1:n) {
    comp_num_outer[i] ~ dcat(ksi_r[1:N])
    comp_num_inner[i] ~ dcat(ksi_sr[comp_num_outer[i],1:M])

    # Extract subject-specific spline basis
    for (row in 1:age_landmarks_per_subj[i]) {
      for (col in 1:num_knots) {
        B_i[i, row, col] <- stacked_spline_basis_mat[pos[i] + row - 1, col]
      }
    }

    # Survival: Poisson trick
    exp_beta_X[i] <- exp(inprod(beta_Ti[comp_num_outer[i], 1:num_betaT],
                                Ti_reg_design_mat[i, 1:num_betaT]))

    for(b in 1:B){
      Theta_ib[i, b] <- lambda_b[comp_num_outer[i], b] * exp_beta_X[i] * H_ib[i, b]
      N_ib[i, b] ~ dpois(Theta_ib[i, b])
    }

    # Baseline confounders
    for(k in 1:num_cont_L0){
      L0_cont[i,k] ~ dnorm(mean = mu_Cont_L0i[comp_num_outer[i], comp_num_inner[i], k],
                           sd = sqrt(sigma_sq_Cont_L0i[comp_num_outer[i], comp_num_inner[i], k]))
    }
    for(k in 1:num_bin_L0){
      L0_bin[i,k] ~ dbern(pr_Bin_L0i[comp_num_outer[i], comp_num_inner[i], k])
    }

    # Longitudinal data (no random intercepts)
    fixed_time_mu_M[i] <- inprod(theta_M_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                 L0_mat[i, 1:K])
    fixed_time_mu_L[i] <- inprod(theta_L_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                 L0_mat[i, 1:K])
    fixed_time_mu_Z[i] <- inprod(theta_Z_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                 L0_mat[i, 1:K])

    for (row in 1:age_landmarks_per_subj[i]) {
      M_i[i, row] ~ dnorm(fixed_time_mu_M[i] +
                            inprod(eta_M_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                   B_i[i, row, 1:num_knots]),
                          sd = sqrt(sigma_sq_M_t[comp_num_outer[i], comp_num_inner[i]]))

      L_i[i, row] ~ dbern(phi(fixed_time_mu_L[i] +
                                   inprod(eta_L_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                          B_i[i, row, 1:num_knots])))

      Z_i[i, row] ~ dbern(phi(fixed_time_mu_Z[i] +
                                   inprod(eta_Z_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                          B_i[i, row, 1:num_knots])))
    }
  }
})


#######################################################################################
# Define constants, data, and inits for EDPM model fitting
#######################################################################################

num_outer_cluster_N_fit = 10
num_inner_cluster_M_fit = 4

constants_fit <- list(
  alpha_bet = 1,
  n = num_subj_fit,
  N = num_outer_cluster_N_fit,
  M = num_inner_cluster_M_fit,
  B = B,
  lambda_star = 100,
  w_b = 1,
  num_betaT = length(coxPH_coeff_Ti_fit),
  K = ncol(L0_df_long_fit),
  num_bin_L0 = num_Bin_L0_fit,
  num_cont_L0 = num_Cont_L0_fit,
  age_landmarks_per_subj = age_landmarks_per_subj_vec_fit,
  pos = pos_fit,
  num_knots = num_eta_covariates_fit
)


data_fit <- list(
  # Survival data
  v_b_diff_vec = v_b_diff_vec,
  N_ib = N_ib_fit,
  H_ib = H_ib_fit,
  mu_betaT_prior = coxPH_coeff_Ti_fit,
  sigSq_betaT_prior = coxPH_sig_sq_Ti_fit,
  Ti_reg_design_mat = as.matrix(Ti_reg_design_mat_fit),

  # Baseline confounders
  L0_mat = as.matrix(L0_df_wide_fit),
  L0_bin = as.matrix(L0_df_wide_fit[, 2]),  # SEX

  L0_cont = as.matrix(L0_df_wide_fit[, 3]),  # BMI
  mu_contL0_prior = c(mu_theta_L0_fit),
  sigSq_contL0_prior = c(sig_sq_theta_L0_fit),

  # Spline data
  stacked_spline_basis_mat = Bi_stacked_matrix_fit,

  # Longitudinal data arrays
  M_i = M_i_array_fit,
  L_i = L_i_array_fit,
  Z_i = Z_i_array_fit,

  # Mt priors
  mu_theta_Mt_prior = mle_coeff_theta_Mt_fit,
  sigSq_theta_Mt_prior = mle_sig_sq_theta_Mt_fit,
  mu_eta_Mt_prior = mle_coeff_eta_Mt_fit,
  sigSq_eta_Mt_prior = mle_sig_sq_eta_Mt_fit,
  sigma_sq_hat_M_t = sigma_sq_hat_Mt_fit,

  # Lt priors
  mu_theta_Lt_prior = mle_coeff_theta_Lt_fit,
  sigSq_theta_Lt_prior = mle_sig_sq_theta_Lt_fit,
  mu_eta_Lt_prior = mle_coeff_eta_Lt_fit,
  sigSq_eta_Lt_prior = mle_sig_sq_eta_Lt_fit,

  # Zt priors
  mu_theta_Zt_prior = mle_coeff_theta_Zt_fit,
  sigSq_theta_Zt_prior = mle_sig_sq_theta_Zt_fit,
  mu_eta_Zt_prior = mle_coeff_eta_Zt_fit,
  sigSq_eta_Zt_prior = mle_sig_sq_eta_Zt_fit
)


inits_fit <- list(
  # Outcome model parameters (outer cluster only)
  beta_Ti = matrix(0, nrow = constants_fit$N, ncol = constants_fit$num_betaT),
  lambda_b = matrix(rgamma(constants_fit$N * constants_fit$B, constants_fit$lambda_star, 1),
                    nrow = constants_fit$N, ncol = constants_fit$B),
  Theta_ib = matrix(0.1, nrow = constants_fit$n, ncol = constants_fit$B),
  exp_beta_X = rep(1, constants_fit$n),

  # Longitudinal mediator parameters M (3D: N x M x K)
  theta_M_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$K)),
  eta_M_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$num_knots)),
  sigma_sq_M_t = array(rinvgamma(constants_fit$N * constants_fit$M, 1, 1),
                       c(constants_fit$N, constants_fit$M)),
  fixed_time_mu_M = rep(0, constants_fit$n),

  # Longitudinal confounder parameters L (3D: N x M x K)
  theta_L_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$K)),
  eta_L_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$num_knots)),
  fixed_time_mu_L = rep(0, constants_fit$n),

  # Treatment assignment parameters Z (3D: N x M x K)
  theta_Z_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$K)),
  eta_Z_t = array(0, c(constants_fit$N, constants_fit$M, constants_fit$num_knots)),
  fixed_time_mu_Z = rep(0, constants_fit$n),

  # Baseline covariates model parameters (3D: N x M x num_L0)
  mu_Cont_L0i = array(rnorm(constants_fit$N * constants_fit$M * constants_fit$num_cont_L0, 0, 100),
                      c(constants_fit$N, constants_fit$M, constants_fit$num_cont_L0)),
  sigma_sq_Cont_L0i = array(rinvgamma(constants_fit$N * constants_fit$M * constants_fit$num_cont_L0, 1, 1),
                            c(constants_fit$N, constants_fit$M, constants_fit$num_cont_L0)),
  pr_Bin_L0i = array(0.5, c(constants_fit$N, constants_fit$M, constants_fit$num_bin_L0)),

  # Spline basis matrix
  B_i = array(0, c(constants_fit$n, max(constants_fit$age_landmarks_per_subj), constants_fit$num_knots)),

  # EDPM parameters
  comp_num_outer = {
    km_outer <- kmeans(cbind(survival_df_wide_fit$T_i, L0_df_wide_fit[, -1]),
                       centers = min(constants_fit$N, constants_fit$n),
                       nstart = 10)
    km_outer$cluster
  },
  comp_num_inner = sample(1:constants_fit$M, size = constants_fit$n, replace = TRUE),
  breaks_r = rbeta(constants_fit$N, 1, 1),
  breaks_sr = matrix(rbeta(constants_fit$N * constants_fit$M, 1, 1),
                     nrow = constants_fit$N, ncol = constants_fit$M),
  alpha_thet = rep(1, constants_fit$N)
)


#######################################################################################
# Fit the EDPM model to replicated data
#######################################################################################

EDPM_model_fit <- nimbleModel(code_EDPM_fit, constants_fit, data_fit, inits_fit)

compile_EDPM_model_fit <- compileNimble(EDPM_model_fit, showCompilerOutput = TRUE)

# MCMC configuration for EDPM
config_MCMC_fit <- configureMCMC(EDPM_model_fit,
                                  useConjugacy = TRUE,
                                  enableWAIC = TRUE,
                                  onlySlice = FALSE,
                                  monitors = c("beta_Ti", "lambda_b",
                                               "theta_M_t", "eta_M_t", "sigma_sq_M_t",
                                               "theta_L_t", "eta_L_t",
                                               "theta_Z_t", "eta_Z_t",
                                               "mu_Cont_L0i", "sigma_sq_Cont_L0i",
                                               "pr_Bin_L0i",
                                               "breaks_r", "breaks_sr",
                                               "ksi_r", "ksi_sr", "alpha_thet",
                                               "logDens"),
                                  monitors2 = c("ksi_r", "ksi_sr"))

config_MCMC_fit$removeSamplers('logDens')
config_MCMC_fit$addSampler(target = 'logDens', type = 'sumLogPostDens')

# Block samplers for correlated parameters (loop over outer x inner clusters)
for (i in 1:num_outer_cluster_N_fit) {
  for (j in 1:num_inner_cluster_M_fit) {
    # Block sample eta_M_t for cluster (i,j)
    config_MCMC_fit$removeSamplers(paste0("eta_M_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"))
    config_MCMC_fit$addSampler(target = paste0("eta_M_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"),
                                type = "RW_block",
                                control = list(adaptive = TRUE, adaptInterval = 100))

    # Block sample eta_L_t for cluster (i,j)
    config_MCMC_fit$removeSamplers(paste0("eta_L_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"))
    config_MCMC_fit$addSampler(target = paste0("eta_L_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"),
                                type = "RW_block",
                                control = list(adaptive = TRUE, adaptInterval = 100))

    # Block sample eta_Z_t for cluster (i,j)
    config_MCMC_fit$removeSamplers(paste0("eta_Z_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"))
    config_MCMC_fit$addSampler(target = paste0("eta_Z_t[", i, ", ", j, ", 1:", constants_fit$num_knots, "]"),
                                type = "RW_block",
                                control = list(adaptive = TRUE, adaptInterval = 100))
  }
}

# Block sample beta_Ti coefficients for each outer cluster
for (i in 1:num_outer_cluster_N_fit) {
  config_MCMC_fit$removeSamplers(paste0("beta_Ti[", i, ", 1:", constants_fit$num_betaT, "]"))
  config_MCMC_fit$addSampler(target = paste0("beta_Ti[", i, ", 1:", constants_fit$num_betaT, "]"),
                              type = "RW_block",
                              control = list(adaptive = TRUE, adaptInterval = 100))
}

# Slice samplers for variance parameters (loop over outer x inner clusters)
for (i in 1:num_outer_cluster_N_fit) {
  for (j in 1:num_inner_cluster_M_fit) {
    config_MCMC_fit$removeSamplers(paste0("sigma_sq_M_t[", i, ", ", j, "]"))
    config_MCMC_fit$addSampler(target = paste0("sigma_sq_M_t[", i, ", ", j, "]"), type = "slice")

    for (k in 1:constants_fit$num_cont_L0) {
      config_MCMC_fit$removeSamplers(paste0("sigma_sq_Cont_L0i[", i, ", ", j, ", ", k, "]"))
      config_MCMC_fit$addSampler(target = paste0("sigma_sq_Cont_L0i[", i, ", ", j, ", ", k, "]"), type = "slice")
    }
  }
}




mcmc_fit <- buildMCMC(config_MCMC_fit)
cmcmc_fit <- compileNimble(mcmc_fit, project = EDPM_model_fit, showCompilerOutput = TRUE)

# burn-in 10000 iterations and save 1 iter for data generation
num_iter_fit = 12500;  num_burnin_fit = 10000;  num_thin_fit = 10;  num_chains_fit= 4





samples_allChains_fit <- runMCMC(cmcmc_fit, niter = num_iter_fit, nburnin = num_burnin_fit,
                                 nchains = num_chains_fit,
                                 setSeed = TRUE, thin = num_thin_fit, WAIC = TRUE)

post_samples_model_fit_list <- samples_allChains_fit$samples   # list of nchains matrices

# Combine all chains into one dataframe (row-bind all chain matrices)
post_samples_model_fit_df <- as.data.frame(do.call(rbind, post_samples_model_fit_list))

# Define variables needed for G-computation that reference the fitted EDPM model
num_outer_cluster_N_fit = constants_fit$N    # Number of outer mixture components (10)
num_inner_cluster_M_fit = constants_fit$M    # Number of inner mixture components (4)
v_b_fit = v_b                                 # Piecewise exponential model disjoint intervals
B_fit = B                                     # Number of piecewise intervals


#######################################################################################
######################################################################################
#######################################################################################














#######################################################################################
###############G-computation###########################################################
#######################################################################################






## Pre-compute spline basis for age grid (for G-computation)

# Pre-compute spline basis for each age in the age grid
# This will be used in G-computation to properly evaluate spline contributions

compute_age_grid_spline_basis = function(age_grid, knots_vec) {
  # Returns a list where each element is the spline basis vector for that age
  lapply(age_grid, function(age) {
    as.vector(get_thinPlateSplines_basis(knots_vec = knots_vec,
                                         timepoints_vec = age))
  })
}






















## Functions to implement G-computation

########################################################################################
######............. NUMERICAL STABILITY UTILITIES FOR LOG-SPACE ...............########
########################################################################################
#
# These functions implement the log-sum-exp trick to avoid numerical underflow
# when multiplying many density values together. Instead of:
#   density_product = prod(f_1, f_2, ..., f_n)  --> underflows to 0
# We use:
#   log_density_sum = sum(log(f_1), log(f_2), ..., log(f_n))  --> stable
#
# When we need normalized weights, we use log-sum-exp:
#   w_r = exp(log_f_r) / sum_r' exp(log_f_r')
#       = exp(log_f_r - max_r) / sum_r' exp(log_f_r' - max_r)  --> stable
########################################################################################

#' Compute log-sum-exp for numerical stability
#' @param log_x Vector of log values
#' @return log(sum(exp(log_x))) computed in a numerically stable way
log_sum_exp = function(log_x) {
  # Handle edge cases
  if(length(log_x) == 0) return(-Inf)
  if(all(is.infinite(log_x) & log_x < 0)) return(-Inf)  # All -Inf

  max_log_x = max(log_x[is.finite(log_x)])

  # Subtract max, exponentiate, sum, then add back max in log space
  return(max_log_x + log(sum(exp(log_x - max_log_x))))
}

#' Compute log-sum-exp row-wise for a matrix
#' @param log_mat Matrix of log values (rows = samples, cols = components)
#' @return Vector of log(rowSums(exp(log_mat))) computed stably
log_sum_exp_rows = function(log_mat) {
  apply(log_mat, 1, log_sum_exp)
}

#' Compute normalized weights from log-densities using log-sum-exp trick
#' @param log_density_mat Matrix of log-densities (rows = MC samples, cols = N*M components)
#' @param log_prior_weights Vector of log prior weights for each component (length N*M)
#' @return Matrix of normalized weights (rows = MC samples, cols = N*M)
compute_weights_from_log_density = function(log_density_mat, log_prior_weights) {
  # log_numerator[i,r] = log_density_mat[i,r] + log_prior_weights[r]
  log_numerator = sweep(log_density_mat, 2, log_prior_weights, FUN = "+")

  # log_denominator[i] = log(sum_r exp(log_numerator[i,r]))
  log_denominator = log_sum_exp_rows(log_numerator)

  # weights[i,r] = exp(log_numerator[i,r] - log_denominator[i])
  weights = exp(sweep(log_numerator, 1, log_denominator, FUN = "-"))

  # Handle any remaining numerical issues
  # If a row has all -Inf log densities, assign equal weights
  bad_rows = !is.finite(log_denominator)
  if(any(bad_rows)) {
    weights[bad_rows, ] = 1 / ncol(weights)
  }

  # Ensure no NaN/NA
  weights[is.na(weights) | is.nan(weights)] = 1 / ncol(weights)

  return(weights)
}

#' Safe log function that handles zeros
#' @param x Numeric vector or matrix
#' @param min_val Minimum value to replace zeros with (default: 1e-300)
#' @return log(x) with zeros replaced by log(min_val)
safe_log = function(x, min_val = 1e-300) {
  x[x <= 0] = min_val
  return(log(x))
}

########################################################################################


# returns matrix of dimensions num_MC_samples by 2
compute_EDPM_cluster_component_number = function(
                         BNPModels_df,
                         num_MC_samples,# number of MC samples to be generated
                         N,
                         M,
                         it   # an integer from 1:Q (number of post iterations)
                         ){
  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N
  outer_comp_vec = sample(x = 1:N, size = num_MC_samples,
                           replace = TRUE, prob = ksi_r_vec)

   # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_col_name = sapply(outer_comp_vec, function(outer_comp) {
   paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
})

   # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_mat_iter = apply(ksi_sr_col_name, c(1,2),
                            function(col_name){BNPModels_df[[col_name]][it]})
   # vector of length num_MC_samples
    inner_comp_vec = apply(ksi_sr_mat_iter, 2,
                           function(ksi_sr){sample(x = c(1:M),size =1,
                                                         replace = TRUE,
                                                         prob = ksi_sr)})

    return_df = data.frame(outer_cluster = outer_comp_vec, inner_cluster = inner_comp_vec)
    return(return_df)
}




sample_L0_bin_single = function(MCdensity= NULL,
                         BNPModels_df,
                         EDPM_cluster_component_number_df,   # df of dim num_MC_samples times 2
                         num_MC_samples,                     # number of MC samples to be generated
                         N,
                         M,
                         it                                  # an integer from 1:Q (number of post iterations)
                         ){

  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_col_name = sapply(1:N, function(outer_comp) {
   paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
})

   # matrix of dimension M by N: a column for each outer cluster
   ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                            function(col_name){BNPModels_df[[col_name]][it]})

   pr_Bin_L0_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("pr_Bin_L0i[", i, ", ", 1:M,", ", 1,  "]"))
   )

   pr_Bin_L0_colnames = pr_Bin_L0_colnames_ordered[pr_Bin_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   pr_Bin_L0_vec_all_clusters = as.numeric(sapply(pr_Bin_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

  # Treat the nested finite mixture model as a single-level mixture model with N*M components and compute component probs
  total_component_prob = c()  #vector of size N*M
  for(i in 1:N){
    total_component_prob = c(total_component_prob, (ksi_r_vec[i] * as.numeric(ksi_sr_mat[,i])))
  }

  if (is.null(MCdensity)) {
  # Extract coefficients for the specific iteration: vector of length num_MCsamples
  param_coeff_pr_Bin_L0_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){BNPModels_df[[paste0("pr_Bin_L0i[", x[1], ", ", x[2],", ", 1,  "]")]][it]}))
  }else{
    ## Compute weights/new mixture probabilities
    weights_num = sweep(MCdensity, 2, total_component_prob, `*`)
    weights_denom=  rowSums(weights_num)
    zero_rows = weights_denom == 0
    weights = weights_num/weights_denom
    # Handle rows where weights_denom was zero
    weights[zero_rows, ] = 1 / ncol(weights)  # Assign equal weights across columns
    component_vec =  apply(weights, 1, function(probabilities) {
      sample(c(1:(N*M)), size = 1, prob = probabilities)
    })
    param_coeff_pr_Bin_L0_vec = pr_Bin_L0_vec_all_clusters[component_vec]
  }

  # Sample the binary outcome from a Bernoulli distribution
  random_samples =  rbinom(num_MC_samples, 1, param_coeff_pr_Bin_L0_vec)

  density_dataframe = as.data.frame(sapply(pr_Bin_L0_vec_all_clusters, function(p) {
                                   dbinom(random_samples, size = 1, prob = p)
                       }))

     return_list = list(
       samples =random_samples,
       density_df = density_dataframe
     )

  return(return_list)

}









# check_sample_L0_bin_single = sample_L0_bin_single(MCdensity= NULL,
#                          BNPModels_df= post_samples_model_fit_df,
#                          EDPM_cluster_component_number_df=check_comp_num_function,
#                          num_MC_samples=100,
#                          N=10,
#                          M=4,
#                          it=55
#                          )
















sample_L0_bin_multiple = function(MCdensity,
                         BNPModels_df,
                         EDPM_cluster_component_number_df,   # df of dim num_MC_samples times 2
                         num_MC_samples,                     # number of MC samples to be generated
                         N,
                         M,
                         L0_bin_number,
                         it                                  # an integer from 1:Q (number of post iterations)
                         ){

  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_col_name = sapply(1:N, function(outer_comp) {
   paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
})

   # matrix of dimension M by N: a column for each outer cluster
   ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                            function(col_name){BNPModels_df[[col_name]][it]})

   pr_Bin_L0_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("pr_Bin_L0i[", i, ", ", 1:M,", ", L0_bin_number, "]"))
   )

   pr_Bin_L0_colnames = pr_Bin_L0_colnames_ordered[pr_Bin_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   pr_Bin_L0_vec_all_clusters = as.numeric(sapply(pr_Bin_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

  # Treat the nested finite mixture model as a single-level mixture model with N*M components and compute component probs
  total_component_prob = c()  #vector of size N*M
  for(i in 1:N){
    total_component_prob = c(total_component_prob, (ksi_r_vec[i] * as.numeric(ksi_sr_mat[,i])))
  }

  if (L0_bin_number == 1) {
  # Extract coefficients for the specific iteration: vector of length num_MCsamples
  param_coeff_pr_Bin_L0_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){
        BNPModels_df[[paste0("pr_Bin_L0i[", x[1], ", ", x[2],", ", 1, "]")]][it]}))
  }else{
    ## Compute weights/new mixture probabilities
    weights_num = sweep(MCdensity, 2, total_component_prob, `*`)
    weights_denom=  rowSums(weights_num)
    zero_rows = weights_denom == 0
    weights = weights_num/weights_denom
    # Handle rows where weights_denom was zero
    weights[zero_rows, ] = 1 / ncol(weights)  # Assign equal weights across columns
    component_vec =  apply(weights, 1, function(probabilities) {
      sample(c(1:(N*M)), size = 1, prob = probabilities)
    })
    param_coeff_pr_Bin_L0_vec = pr_Bin_L0_vec_all_clusters[component_vec]
  }

  # Sample the binary outcome from a Bernoulli distribution
  random_samples =  rbinom(num_MC_samples, 1, param_coeff_pr_Bin_L0_vec)

  density_dataframe = as.data.frame(sapply(pr_Bin_L0_vec_all_clusters, function(p) {
                                   dbinom(random_samples, size = 1, prob = p)
                       }))

     return_list = list(
       samples =random_samples,
       density_df = density_dataframe
     )

  return(return_list)

}






 # check_sample_L0_bin_multiple1 = sample_L0_bin_multiple(
 #                           MCdensity= matrix(1, 100, 10*4),
 #                          BNPModels_df= post_samples_model_fit_df,
 #                          EDPM_cluster_component_number_df=check_comp_num_function,
 #                          num_MC_samples=100,
 #                          N=10,
 #                          M=4,
 #                          L0_bin_number = 1,
 #                          it=5
 #                          )
 # 
 # density_df_temp = check_sample_L0_bin_multiple1$density_df
 # 
#  check_sample_L0_bin_multiple2 = sample_L0_bin_multiple(
#                           MCdensity= density_df_temp,
#                           BNPModels_df= post_samples_model_fit_df,
#                           EDPM_cluster_component_number_df=check_comp_num_function,
#                           num_MC_samples=100,
#                           N=10,
#                           M=4,
#                           L0_bin_number = 4,
#                           it=5
#                           )
# 
# density_df_temp = density_df_temp * check_sample_L0_bin_multiple2$density_df















sample_L0_cont_single = function(MCdensity= NULL,
                         BNPModels_df,
                         EDPM_cluster_component_number_df,   # df of dim num_MC_samples times 2
                         num_MC_samples,                     # number of MC samples to be generated
                         N,
                         M,
                         number_of_L0_bin,
                         it                                  # an integer from 1:Q (number of post iterations)
){

  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_col_name = sapply(1:N, function(outer_comp) {
   paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
})

   # matrix of dimension M by N: a column for each outer cluster
   ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                            function(col_name){BNPModels_df[[col_name]][it]})

   mu_Cont_L0_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("mu_Cont_L0i[", i, ", ", 1:M,", ", 1, "]"))
   )

   mu_Cont_L0_colnames = mu_Cont_L0_colnames_ordered[mu_Cont_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   mu_Cont_L0_vec_all_clusters = as.numeric(sapply(mu_Cont_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

   sigma_sq_Cont_L0_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("sigma_sq_Cont_L0i[", i, ", ", 1:M,", ", 1, "]"))
   )

   sigma_sq_Cont_L0_colnames =  sigma_sq_Cont_L0_colnames_ordered[
                                    sigma_sq_Cont_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   sigma_sq_Cont_L0_vec_all_clusters = as.numeric(sapply(sigma_sq_Cont_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

  # treat the nested finite mixture model as a single-level mixture model with N*M  components and compute component probs
  total_component_prob = c()  #vector of size N*M
  for(i in 1:N){
    total_component_prob = c(total_component_prob, (ksi_r_vec[i] *
                                                      as.numeric(ksi_sr_mat[,i])))
  }

  if (number_of_L0_bin ==0) {
  # Extract coefficients for the specific iteration: vectors of length num_MCsamples
  param_coeff_mean_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){BNPModels_df[[paste0("mu_Cont_L0i[", x[1], ", ", x[2],", ", 1, "]")]][it]}))

  param_coeff_var_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){BNPModels_df[[paste0("sigma_sq_Cont_L0i[", x[1], ", ", x[2],", ", 1, "]")]][it]}))

  }else{
    ## Compute weights/new mixture probabilities
    weights_num = sweep(MCdensity, 2, total_component_prob, `*`)
    weights_denom=  rowSums(weights_num)
    zero_rows = weights_denom == 0
    weights = weights_num/weights_denom
    # Handle rows where weights_denom was zero
    weights[zero_rows, ] = 1 / ncol(weights)  # Assign equal weights across columns
    component_vec =  apply(weights, 1, function(probabilities) {
      sample(c(1:(N*M)), size = 1, prob = probabilities)
    })
    param_coeff_mean_vec = mu_Cont_L0_vec_all_clusters[component_vec]
    param_coeff_var_vec = sigma_sq_Cont_L0_vec_all_clusters[component_vec]
  }

  # Sample the continuous outcome from a Normal distribution
  random_samples = rnorm(n = num_MC_samples,
                              mean = param_coeff_mean_vec, sd = sqrt(param_coeff_var_vec))

  density_dataframe=  as.data.frame(sapply(1:(N*M), function(i) {
                              dnorm(x = random_samples,
                                    mean = mu_Cont_L0_vec_all_clusters[i],
                                    sd = sqrt(sigma_sq_Cont_L0_vec_all_clusters[i]))
                       }))

  return_list = list(
    samples =random_samples,
    density_df = density_dataframe
  )
  return(return_list)

}














sample_L0_cont_multiple = function(MCdensity= NULL,
                         BNPModels_df,
                         EDPM_cluster_component_number_df,   # df of dim num_MC_samples times 2
                         num_MC_samples,                     # number of MC samples to be generated
                         N,
                         M,
                         L0_cont_number,
                         number_of_L0_bin,
                         it                                  # an integer from 1:Q (number of post iterations)
){

  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by num_MC_samples: a column for each MC sample
   ksi_sr_col_name = sapply(1:N, function(outer_comp) {
   paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
})

   # matrix of dimension M by N: a column for each outer cluster
   ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                            function(col_name){BNPModels_df[[col_name]][it]})

   mu_Cont_L0_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("mu_Cont_L0i[", i, ", ", 1:M,", ", L0_cont_number, "]"))
   )

   mu_Cont_L0_colnames = mu_Cont_L0_colnames_ordered[mu_Cont_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   mu_Cont_L0_vec_all_clusters = as.numeric(sapply(mu_Cont_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

   sigma_sq_Cont_L0_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("sigma_sq_Cont_L0i[", i, ", ", 1:M,", ", L0_cont_number, "]"))
   )

   sigma_sq_Cont_L0_colnames =  sigma_sq_Cont_L0_colnames_ordered[
                                    sigma_sq_Cont_L0_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #vector of size N*M
   sigma_sq_Cont_L0_vec_all_clusters = as.numeric(sapply(sigma_sq_Cont_L0_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

  # treat the nested finite mixture model as a single-level mixture model with N*M  components and compute component probs
  total_component_prob = c()  #vector of size N*M
  for(i in 1:N){
    total_component_prob = c(total_component_prob, (ksi_r_vec[i] *
                                                      as.numeric(ksi_sr_mat[,i])))
  }

  if (number_of_L0_bin ==0) {
  # Extract coefficients for the specific iteration: vectors of length num_MCsamples
  param_coeff_mean_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){
        BNPModels_df[[paste0("mu_Cont_L0i[", x[1], ", ", x[2],", ", L0_cont_number, "]")]][it]}))

  param_coeff_var_vec = as.numeric(apply(EDPM_cluster_component_number_df,1,
      function(x){BNPModels_df[[paste0("sigma_sq_Cont_L0i[", x[1], ", ", x[2],", ", L0_cont_number, "]")]][it]}))

  }else{
    ## Compute weights/new mixture probabilities
    weights_num = sweep(MCdensity, 2, total_component_prob, `*`)
    weights_denom=  rowSums(weights_num)
    zero_rows = weights_denom == 0
    weights = weights_num/weights_denom
    # Handle rows where weights_denom was zero
    weights[zero_rows, ] = 1 / ncol(weights)  # Assign equal weights across columns
    component_vec =  apply(weights, 1, function(probabilities) {
      sample(c(1:(N*M)), size = 1, prob = probabilities)
    })
    param_coeff_mean_vec = mu_Cont_L0_vec_all_clusters[component_vec]
    param_coeff_var_vec = sigma_sq_Cont_L0_vec_all_clusters[component_vec]
  }

  # Sample the continuous outcome from a Normal distribution
  random_samples = rnorm(n = num_MC_samples, mean = param_coeff_mean_vec,
                         sd = sqrt(param_coeff_var_vec))

  density_dataframe=  as.data.frame(sapply(1:(N*M), function(i) {
                              dnorm(x = random_samples,
                                    mean = mu_Cont_L0_vec_all_clusters[i],
                                    sd = sqrt(sigma_sq_Cont_L0_vec_all_clusters[i]))
                       }))

  return_list = list(
    samples =random_samples,
    density_df = density_dataframe
  )
  return(return_list)

}







 # check1_sample_L0_cont = sample_L0_cont_multiple(MCdensity= NULL,
 #                          BNPModels_df= post_samples_model_fit_df,
 #                          EDPM_cluster_component_number_df=check_comp_num_function,
 #                          num_MC_samples =100,
 #                          N=10,
 #                          M=4,
 #                          L0_cont_number =0,
 #                          number_of_L0_bin = 4,
 #                          it=55)

# check2_sample_L0_cont1 = sample_L0_cont_multiple(
#                           MCdensity= density_df_temp,
#                           BNPModels_df= post_samples_model_fit_df,
#                           EDPM_cluster_component_number_df=check_comp_num_function,
#                           num_MC_samples =100,
#                           N=10,
#                           M=4,
#                           L0_cont_number = 1,
#                           number_of_L0_bin = 4,
#                           it=55)
# check2_sample_L0_cont2 = sample_L0_cont_multiple(
#                           MCdensity= check_sample_L0_bin_single$density_df,
#                           BNPModels_df= post_samples_model_fit_df,
#                           EDPM_cluster_component_number_df=check_comp_num_function,
#                           num_MC_samples =100,
#                           N=10,
#                           M=4,
#                           L0_cont_number = 2,
#                           number_of_L0_bin = 4,
#                           it=55)











get_Zt_density_df = function(x,                                  #vector at which we want to compute the density
                             MCdata,
                             BNPModels_df,
                             age_grid_spline_basis,              # list of spline basis vectors for each age
                             bi_Z_vec,                           # pre-sampled random effects for treatment
                             num_MC_samples,                     # number of MC samples to be generated
                             N,
                             M,
                             num_theta_param,                    # number of L0 INCLUDING intercept
                             num_eta_param,                      # number of spline coefficients (D)
                             age_grid_index,                     # k in a_1, ..., a_K
                             it,                                 # an integer from 1:Q (number of post iterations)
                             return_log = TRUE                   # return log-densities for numerical stability
){

  #extract theta coefficients for the specific iteration ( param_coeff_theta_Zt_df is a num_components * num_theta_param dim. matrix)
  param_coeff_theta_Zt_df = matrix(nrow = N*M, ncol = num_theta_param)
  for(k in 1:num_theta_param){
    theta_Zt_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("theta_Z_t[", i, ", ", 1:M,", ", k, "]"))
   )

   theta_Zt_colnames =  theta_Zt_colnames_ordered[theta_Zt_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   #df with nrow = N.M, ncol = num_theta_param
   param_coeff_theta_Zt_df[,k] = as.numeric(sapply(theta_Zt_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))
  }

  #extract eta coefficients for the specific iteration (param_coeff_eta_Zt_mat is a (N*M) x num_eta_param matrix)
  param_coeff_eta_Zt_mat = matrix(nrow = N*M, ncol = num_eta_param)
  for(d in 1:num_eta_param){
    eta_Zt_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("eta_Z_t[", i, ", ", 1:M,", ", d, "]"))
    )

    eta_Zt_colnames =  eta_Zt_colnames_ordered[eta_Zt_colnames_ordered %in%
                                                     colnames(BNPModels_df)]
    # Matrix with nrow = N*M, ncol = num_eta_param (D)
    param_coeff_eta_Zt_mat[,d] = as.numeric(sapply(eta_Zt_colnames,
                                          function(col_name) BNPModels_df[[col_name]][it]))
  }

  # Get spline basis for this age
  B_i_at_age = age_grid_spline_basis[[age_grid_index]]  # Vector of length D

  # Compute spline contribution for each cluster: eta %*% B_i(a_k)
  # This is a vector of length N*M
  eta_contribution = as.vector(param_coeff_eta_Zt_mat %*% B_i_at_age)

  # Fixed effects: theta * L0 (num_MC_samples x N*M matrix)
  # Use drop=FALSE to ensure MCdata maintains matrix structure
  theta_contribution = as.matrix(MCdata[, 1:num_theta_param, drop = FALSE]) %*%
                       t(as.matrix(param_coeff_theta_Zt_df))

  # Add spline contribution to each column (cluster)
  fixed_effects_mat = sweep(theta_contribution, 2, eta_contribution, FUN = "+")

  # Use the pre-sampled random effects (passed as parameter)
  bi_Zt = bi_Z_vec

  density_df_prob = pnorm(fixed_effects_mat + bi_Zt) # this is num_MCsample * MN dim df

  if(return_log) {
    # Return LOG-densities for numerical stability
    log_density_dataframe = as.matrix(sapply(1:(N*M), function(col_idx) {
      p = density_df_prob[, col_idx]
      # Clamp probabilities to avoid log(0)
      p = pmax(pmin(p, 1 - 1e-15), 1e-15)
      x * log(p) + (1 - x) * log(1 - p)
    }))
    return(log_density_dataframe)
  } else {
    # Original behavior: return raw densities
    density_dataframe = as.data.frame(apply(density_df_prob, 2, function(p) {
      dbinom(x, size = 1, prob = p)
    }))
    return(density_dataframe)
  }
}





 # check_get_Zt_density_df = get_Zt_density_df(x = rbinom(100,1, 0.25),
 #                              MCdata = cbind(rep(1,100),
 #                                             check_sample_L0_bin_single$samples,
 #                                             check2_sample_L0_cont1$samples,
 #                                             check2_sample_L0_cont2$samples),
 #                              BNPModels_df = post_samples_model_fit_df,
 #                              age_grid = knots,
 #                              num_MC_samples=100,
 #                              N=10,
 #                              M=4,
 #                              num_theta_param=4,
 #                              num_eta_param=5,
 #                              age_grid_index =2,
 #                              it=55)
 






# Accepts LOG-densities and returns LOG-densities for numerical stability
sample_binary_Lt = function(MCdata,                             # MC data upto this point in the temporal order
                     MClogdensity,                       # MC LOG-density upto this point (matrix of log values)
                     BNPModels_df,
                     age_grid_spline_basis,              # list of spline basis vectors for each age
                     bi_L_vec,                           # pre-sampled random effects for confounder
                     num_MC_samples,                     # number of MC samples to be generated
                     N,
                     M,
                     num_theta_param,                    # number of L0 INCLUDING intercept
                     num_eta_param,                      # number of spline coefficients
                     age_grid_index,                     # k in a_1, ..., a_K
                     it                                  # an integer from 1:Q (number of post iterations)
){

  #extract coefficients for the specific iteration ( param_coeff_theta_Lt_df is a num_components * num_L0 dim. matrix)
  param_coeff_theta_Lt_df = matrix(nrow = N*M, ncol = num_theta_param)
  for(k in 1:num_theta_param){
    theta_Lt_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("theta_L_t[", i, ", ", 1:M,", ", k, "]"))
   )

   theta_Lt_colnames =  theta_Lt_colnames_ordered[theta_Lt_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   param_coeff_theta_Lt_df[,k] = as.numeric(sapply(theta_Lt_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))
  }

  #extract eta coefficients for the specific iteration (param_coeff_eta_Lt_mat is a (N*M) x num_eta_param matrix)
  param_coeff_eta_Lt_mat = matrix(nrow = N*M, ncol = num_eta_param)
  for(d in 1:num_eta_param){
    eta_Lt_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("eta_L_t[", i, ", ", 1:M,", ", d, "]"))
    )

    eta_Lt_colnames =  eta_Lt_colnames_ordered[eta_Lt_colnames_ordered %in%
                                                     colnames(BNPModels_df)]
    param_coeff_eta_Lt_mat[,d] = as.numeric(sapply(eta_Lt_colnames,
                                          function(col_name) BNPModels_df[[col_name]][it]))
  }

  # Get spline basis for this age
  B_i_at_age = age_grid_spline_basis[[age_grid_index]]  # Vector of length D

  # Compute spline contribution for each cluster: eta %*% B_i(a_k)
  eta_contribution = as.vector(param_coeff_eta_Lt_mat %*% B_i_at_age)

  # Fixed effects: theta * L0 (num_MC_samples x N*M matrix)
  theta_contribution = as.matrix(MCdata[, 1:num_theta_param, drop = FALSE]) %*%
                       t(as.matrix(param_coeff_theta_Lt_df))

  # Add spline contribution to each column (cluster)
  fixed_effects_mat = sweep(theta_contribution, 2, eta_contribution, FUN = "+")

  #get the col num of all cols whose name begin with ksi_r
  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by N
  ksi_sr_col_name = sapply(1:N, function(outer_comp) {
    paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
  })

  ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                     function(col_name){BNPModels_df[[col_name]][it]})

  # Use the pre-sampled random effects
  bi_Lt = bi_L_vec

  # Compute LOG prior weights for each component (length N*M)
  log_prior_weights = c()
  for(i in 1:N){
    log_prior_weights = c(log_prior_weights, log(ksi_r_vec[i]) +
                           log(as.numeric(ksi_sr_mat[,i])))
  }

  # Compute normalized weights using log-sum-exp trick
  # MClogdensity is now a matrix of LOG-densities
  weights = compute_weights_from_log_density(MClogdensity, log_prior_weights)

  # Sample component for each MC sample
  component_vec = apply(weights, 1, function(probabilities) {
    sample(c(1:(N*M)), size = 1, prob = probabilities)
  })

  # Extract sampling probability params based on the component number drawn
  theta_Lt_sample_df = param_coeff_theta_Lt_df[component_vec, , drop=FALSE]
  eta_Lt_sample_mat = param_coeff_eta_Lt_mat[component_vec, , drop=FALSE]

  # Get spline basis for this age
  B_i_at_age = age_grid_spline_basis[[age_grid_index]]

  # Compute eta %*% B_i(a_k) for each MC sample
  eta_Lt_sample_contribution = as.vector(eta_Lt_sample_mat %*% B_i_at_age)

  # Compute sampling probability for num_MC_samples MC samples
  theta_Lt_prob = pnorm(rowSums(MCdata[, 1:num_theta_param, drop = FALSE] * theta_Lt_sample_df)
                        + eta_Lt_sample_contribution
                        + bi_Lt)
  # Sample the binary outcome from a Bernoulli distribution
  random_samples = rbinom(num_MC_samples, 1, theta_Lt_prob)

  # Compute LOG-densities for the sampled values
  density_df_prob = pnorm(fixed_effects_mat + bi_Lt) # num_MCsample * N*M dim

  # Compute log-densities: log(dbinom(x, 1, p)) = x*log(p) + (1-x)*log(1-p)
  log_density_mat = as.matrix(sapply(1:(N*M), function(col_idx) {
    p = density_df_prob[, col_idx]
    # Clamp probabilities to avoid log(0)
    p = pmax(pmin(p, 1 - 1e-15), 1e-15)
    random_samples * log(p) + (1 - random_samples) * log(1 - p)
  }))

  return_list = list(
    samples = random_samples,
    log_density_df = log_density_mat  # NOW RETURNS LOG-DENSITIES
  )
  return(return_list)
}





# check_sample_Lt = sample_binary_Lt(
#                               MCdata = cbind(rep(1,100),
#                                              check_sample_L0_bin_single$samples,
#                                              check2_sample_L0_cont1$samples,
#                                              check2_sample_L0_cont2$samples),
#                               MCdensity = check_get_Zt_density_df,
#                               BNPModels_df = post_samples_model_fit_df,
#                               age_grid = knots,
#                               num_MC_samples=100,
#                               N=10,
#                               M=4,
#                               num_theta_param=4,
#                               num_eta_param=5,
#                               age_grid_index =2,
#                               it=55)


















# Accepts LOG-densities and returns LOG-densities for numerical stability
sample_continuous_Mt = function(MCdata,                             # MC data upto this point in the temporal order
                     MClogdensity,                       # MC LOG-density upto this point (matrix of log values)
                     BNPModels_df,
                     age_grid_spline_basis,              # list of spline basis vectors for each age
                     bi_M_vec,                           # pre-sampled random effects for mediator
                     num_MC_samples,                     # number of MC samples to be generated
                     N,
                     M,
                     num_theta_param,                    # number of L0 INCLUDING intercept
                     num_eta_param,                      # number of spline coefficients
                     age_grid_index,                     # k in a_1, ..., a_K
                     it                                  # an integer from 1:Q (number of post iterations)
){

  #extract coefficients for the specific iteration
  param_coeff_theta_Mt_df = matrix(nrow = N*M, ncol = num_theta_param)
  for(k in 1:num_theta_param){
    theta_Mt_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("theta_M_t[", i, ", ", 1:M,", ", k, "]"))
   )

   theta_Mt_colnames =  theta_Mt_colnames_ordered[theta_Mt_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   param_coeff_theta_Mt_df[,k] = as.numeric(sapply(theta_Mt_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))
  }

  sigSq_Mt_colnames_ordered = unlist(
    lapply(1:N, function(i) paste0("sigma_sq_M_t[", i, ", ", 1:M, "]"))
   )

   sigSq_Mt_colnames =  sigSq_Mt_colnames_ordered[sigSq_Mt_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
   # vector of length NM
   param_coeff_var_vec = as.numeric(sapply(sigSq_Mt_colnames,
                                        function(col_name) BNPModels_df[[col_name]][it]))

  #extract eta coefficients for the specific iteration
  param_coeff_eta_Mt_mat = matrix(nrow = N*M, ncol = num_eta_param)
  for(d in 1:num_eta_param){
    eta_Mt_colnames_ordered = unlist(
      lapply(1:N, function(i) paste0("eta_M_t[", i, ", ", 1:M,", ", d, "]"))
    )

    eta_Mt_colnames =  eta_Mt_colnames_ordered[eta_Mt_colnames_ordered %in%
                                                     colnames(BNPModels_df)]
    param_coeff_eta_Mt_mat[,d] = as.numeric(sapply(eta_Mt_colnames,
                                          function(col_name) BNPModels_df[[col_name]][it]))
  }

  # Get spline basis for this age
  B_i_at_age = age_grid_spline_basis[[age_grid_index]]

  # Compute spline contribution for each cluster
  eta_contribution = as.vector(param_coeff_eta_Mt_mat %*% B_i_at_age)

  # Fixed effects: theta * L0 (num_MC_samples x N*M matrix)
  theta_contribution = as.matrix(MCdata[, 1:num_theta_param, drop = FALSE]) %*%
                       t(as.matrix(param_coeff_theta_Mt_df))

  # Add spline contribution to each column (cluster)
  fixed_effects_mat = sweep(theta_contribution, 2, eta_contribution, FUN = "+")

  #get the col num of all cols whose name begin with ksi_r
  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num])

  # matrix of dimension M by N
  ksi_sr_col_name = sapply(1:N, function(outer_comp) {
    paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
  })

  ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                     function(col_name){BNPModels_df[[col_name]][it]})

  # Use the pre-sampled random effects
  bi_Mt = bi_M_vec

  # Compute LOG prior weights for each component (length N*M)
  log_prior_weights = c()
  for(i in 1:N){
    log_prior_weights = c(log_prior_weights, log(ksi_r_vec[i]) +
                           log(as.numeric(ksi_sr_mat[,i])))
  }

  # Compute normalized weights using log-sum-exp trick
  weights = compute_weights_from_log_density(MClogdensity, log_prior_weights)

  # Sample component for each MC sample
  component_vec = apply(weights, 1, function(probabilities) {
    sample(c(1:(N*M)), size = 1, prob = probabilities)
  })

  # Extract sampling probability params based on the component number drawn
  theta_Mt_sample_df = param_coeff_theta_Mt_df[component_vec, , drop=FALSE]
  eta_Mt_sample_mat = param_coeff_eta_Mt_mat[component_vec, , drop=FALSE]

  # Extract sampling var param based on the component number drawn
  var_sample_vec = param_coeff_var_vec[component_vec]

  # Get spline basis for this age
  B_i_at_age = age_grid_spline_basis[[age_grid_index]]

  # Compute eta %*% B_i(a_k) for each MC sample
  eta_Mt_sample_contribution = as.vector(eta_Mt_sample_mat %*% B_i_at_age)

  # Compute sampling mean for num_MC_samples MC samples
  mean_sample_vec = rowSums(MCdata[, 1:num_theta_param, drop = FALSE] * theta_Mt_sample_df) +
                    eta_Mt_sample_contribution +
                    bi_Mt

  # Sample from a Normal distribution
  random_samples = rnorm(num_MC_samples, mean_sample_vec, sqrt(var_sample_vec))

  # Compute LOG-densities for the sampled values
  density_df_mean = fixed_effects_mat + bi_Mt  # num_MCsample * N*M dim

  # Compute log-densities: log(dnorm(x, mu, sigma)) = -0.5*log(2*pi*sigma^2) - (x-mu)^2/(2*sigma^2)
  log_density_mat = as.matrix(sapply(1:(N*M), function(col_idx) {
    mu = density_df_mean[, col_idx]
    sigma_sq = param_coeff_var_vec[col_idx]
    # Ensure variance is positive
    sigma_sq = pmax(sigma_sq, 1e-15)
    -0.5 * log(2 * pi * sigma_sq) - (random_samples - mu)^2 / (2 * sigma_sq)
  }))

  return_list = list(
    samples = random_samples,
    log_density_df = log_density_mat  # NOW RETURNS LOG-DENSITIES
  )
  return(return_list)
}



# check_sample_Mt = sample_continuous_Mt(
#                               MCdata = cbind(rep(1,100),
#                                              check_sample_L0_bin_single$samples,
#                                              check2_sample_L0_cont1$samples,
#                                              check2_sample_L0_cont2$samples),
#                               MCdensity = check_sample_Lt$density_df,
#                               BNPModels_df = post_samples_model_fit_df,
#                               age_grid = knots,
#                               num_MC_samples=100,
#                               N=10,
#                               M=4,
#                               num_theta_param=4,
#                               num_eta_param=5,
#                               age_grid_index =2,
#                               it=55)







# Accepts LOG-densities for numerical stability
compute_surv_age_grid = function(MCdata,              # MC data upto this point in the temporal order
                     MClogdensity,                    # MC LOG-density upto this point (matrix of log values)
                     BNPModels_df,
                     age_grid,
                     age_grid_index,                     # k in a_1, ..., a_K
                     previous_age = NULL,                # a_{k-1} for interval-specific hazard
                     age = age_grid[age_grid_index],
                     num_MC_samples,                     # number of MC samples to be generated
                     N,
                     M,
                     lambda0_piecewise_exp_model_disjoint_intervals_vec,  # disjoint age interval vector
                     num_beta_Cox_model_param,           # number of Cox regression param
                     num_lambda_b_param,
                     it                                  # an integer from 1:Q (number of post iterations)
){

  # DIAGNOSTIC: Check input log-densities for issues
  if(any(is.na(MClogdensity)) | any(is.nan(MClogdensity))) {
    num_bad_density = sum(is.na(MClogdensity) | is.nan(MClogdensity))
    cat("WARNING:", num_bad_density, "NaN/NA in input MClogdensity at age", age, "\n")
    # Replace NaN/NA with a large negative value (log of tiny density)
    MClogdensity[is.na(MClogdensity) | is.nan(MClogdensity)] = -700
  }

  ###############################################################################
  ########################### Extract parameters ################################
  ###############################################################################

  #extract Cox model coefficients for the specific iteration
  beta_Cox_colnames_ordered = unlist(lapply(1:N, function(i) paste0("beta_Ti[",
                                   i, ", ", 1:num_beta_Cox_model_param, "]")))
  beta_Cox_colnames =  beta_Cox_colnames_ordered[beta_Cox_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
  param_Cox_coeff_mean_df = matrix(sapply(beta_Cox_colnames,
                            function(col_name) BNPModels_df[[col_name]][it]),
                            nrow = N, ncol = num_beta_Cox_model_param, byrow = TRUE)

  #extract baseline hazard coefficients for the specific iteration
  lambda_b_colnames_ordered = unlist(lapply(1:N, function(i) paste0("lambda_b[",
                                   i, ", ", 1:num_lambda_b_param, "]")))
  lambda_b_colnames =  lambda_b_colnames_ordered[lambda_b_colnames_ordered %in%
                                                   colnames(BNPModels_df)]
  lambda_b_coeff_df = matrix(sapply(lambda_b_colnames,
                            function(col_name) BNPModels_df[[col_name]][it]),
                            nrow = N, ncol = num_lambda_b_param, byrow = TRUE)

  ###############################################################################
  ################# Figure out cluster membership for each MC sample ############
  ###############################################################################

  #get the col num of all cols whose name begin with ksi_r
  ksi_r_col_num = grep("^ksi_r\\[\\d+\\]$", colnames(BNPModels_df))
  ksi_r_vec = as.numeric(BNPModels_df[it, ksi_r_col_num]) # outer comp prob vec of length N

  # matrix of dimension M by N
  ksi_sr_col_name = sapply(1:N, function(outer_comp) {
    paste0("ksi_sr[", outer_comp, ", ", 1:M, "]")
  })

  ksi_sr_mat = apply(ksi_sr_col_name, c(1,2),
                     function(col_name){BNPModels_df[[col_name]][it]})

  ksi_sr_df = as.data.frame(t(ksi_sr_mat)) # nrow = N, ncol = M, sum(row) =1

  # Compute weights using LOG-SUM-EXP trick for numerical stability
  # For survival, we need to marginalize over OUTER clusters (N) after marginalizing over inner clusters (M)

  log_weights_outer = matrix(0, nrow = num_MC_samples, ncol = N)

  for (r in 1:N) {
    start_col = (r - 1) * M + 1
    end_col = r * M

    # Log-densities for inner clusters within outer cluster r
    log_density_block = as.matrix(MClogdensity[, start_col:end_col, drop = FALSE])

    # Log inner cluster weights for outer cluster r
    log_inner_weights = log(as.numeric(ksi_sr_df[r,]))

    # Add log inner weights to log densities
    log_density_plus_inner = sweep(log_density_block, 2, log_inner_weights, FUN = "+")

    # Log-sum-exp over inner clusters for each MC sample
    log_marginal_over_inner = apply(log_density_plus_inner, 1, log_sum_exp)

    # Add log outer cluster weight
    log_weights_outer[, r] = log_marginal_over_inner + log(ksi_r_vec[r])
  }

  # Normalize weights using log-sum-exp
  log_denom = apply(log_weights_outer, 1, log_sum_exp)
  weights = exp(sweep(log_weights_outer, 1, log_denom, FUN = "-"))

  # Handle numerical issues
  bad_rows = !is.finite(log_denom) | apply(weights, 1, function(x) any(is.na(x) | is.nan(x)))
  if(any(bad_rows)) {
    weights[bad_rows, ] = 1 / N
  }




  ###############################################################################
  ############### Compute cumulative hazard for each MC sample  #################
  ###############################################################################

  # exp(l_0 * \beta): this is num_MCsample * N dim df
  # NOTE: MCdata is passed WITHOUT the intercept column, so use all columns
  # The intercept is removed in MCInteg before calling this function
  linear_predictor = as.matrix(MCdata) %*% t(as.matrix(param_Cox_coeff_mean_df))

  # DIAGNOSTIC: Check for extreme values in linear predictor before exp()
  if(any(is.na(linear_predictor)) | any(is.nan(linear_predictor))) {
    cat("WARNING: NaN/NA in linear predictor at age", age, "\n")
  }
  if(any(linear_predictor > 100, na.rm=TRUE)) {
    cat("WARNING: Extreme linear predictor values (>100) at age", age, "\n")
    cat("  Range: [", min(linear_predictor, na.rm=TRUE), ",", max(linear_predictor, na.rm=TRUE), "]\n")
  }

  exponential_component_df = exp(linear_predictor)

  # CRITICAL FIX: Compute INTERVAL-SPECIFIC cumulative hazard
  # If previous_age is NULL, compute from age 0 (baseline)
  # Otherwise, compute ONLY from previous_age to current age
  if (is.null(previous_age)) {
    start_age = 0
  } else {
    start_age = previous_age
  }

  # Get piecewise intervals for the interval [start_age, age]
  # Intervals that overlap with [start_age, age]
  vb_vec_start = lambda0_piecewise_exp_model_disjoint_intervals_vec[
    lambda0_piecewise_exp_model_disjoint_intervals_vec <= age]

  vb_vec_before_start = lambda0_piecewise_exp_model_disjoint_intervals_vec[
    lambda0_piecewise_exp_model_disjoint_intervals_vec <= start_age]

  # Find which interval start_age and age fall into
  b_index_start = findInterval(start_age, lambda0_piecewise_exp_model_disjoint_intervals_vec)
  b_index_end = findInterval(age, lambda0_piecewise_exp_model_disjoint_intervals_vec)
  b_index_end = min(b_index_end, num_lambda_b_param)  # Cap at max interval

  # Initialize cumulative hazard contribution
  sum_lambda_c_times_vcdiff = rep(0, N)

  # Case 1: start_age and age are in the SAME piecewise interval
  if (b_index_start == b_index_end && b_index_end > 0) {
    # Simple: just (age - start_age) * lambda_b[b_index]
    sum_lambda_c_times_vcdiff = (age - start_age) * lambda_b_coeff_df[, b_index_end]

  } else {
    # Case 2: start_age and age span MULTIPLE intervals

    # Part A: Partial contribution from the interval containing start_age
    if (b_index_start > 0 && b_index_start <= num_lambda_b_param) {
      # Contribution from start_age to the end of its interval
      interval_end = lambda0_piecewise_exp_model_disjoint_intervals_vec[b_index_start + 1]
      sum_lambda_c_times_vcdiff = sum_lambda_c_times_vcdiff +
        (interval_end - start_age) * lambda_b_coeff_df[, b_index_start]
    }

    # Part B: Full contribution from complete intervals between start and end
    if (b_index_end > b_index_start + 1) {
      # Intervals fully contained in [start_age, age]
      for (c in (b_index_start + 1):(b_index_end - 1)) {
        if (c <= num_lambda_b_param) {
          interval_length = lambda0_piecewise_exp_model_disjoint_intervals_vec[c + 1] -
                           lambda0_piecewise_exp_model_disjoint_intervals_vec[c]
          sum_lambda_c_times_vcdiff = sum_lambda_c_times_vcdiff +
            interval_length * lambda_b_coeff_df[, c]
        }
      }
    }

    # Part C: Partial contribution from the interval containing age
    if (b_index_end > 0 && b_index_end <= num_lambda_b_param) {
      interval_start = lambda0_piecewise_exp_model_disjoint_intervals_vec[b_index_end]
      sum_lambda_c_times_vcdiff = sum_lambda_c_times_vcdiff +
        (age - interval_start) * lambda_b_coeff_df[, b_index_end]
    }
  }


  # \Gamma(start_age, age): this is num_MCsample * N dim df
  # This now represents cumulative hazard for the INTERVAL [start_age, age]
  cum_hazard_df = sweep(exponential_component_df, 2, sum_lambda_c_times_vcdiff, FUN = `*`)

  # DIAGNOSTIC: Check for NaN in cumulative hazard
  if(any(is.na(cum_hazard_df)) | any(is.nan(cum_hazard_df))) {
    cat("WARNING: NaN/NA in cum_hazard_df at age", age, "\n")
    cat("  exponential_component_df has NaN:", any(is.na(exponential_component_df) | is.nan(exponential_component_df)), "\n")
    cat("  sum_lambda_c_times_vcdiff has NaN:", any(is.na(sum_lambda_c_times_vcdiff) | is.nan(sum_lambda_c_times_vcdiff)), "\n")
    cat("  sum_lambda_c_times_vcdiff range: [", min(sum_lambda_c_times_vcdiff, na.rm=TRUE), ",", max(sum_lambda_c_times_vcdiff, na.rm=TRUE), "]\n")
  }

  local_cdf_df = 1- exp(-cum_hazard_df)

  # DIAGNOSTIC: Check for NaN in local CDF
  if(any(is.na(local_cdf_df)) | any(is.nan(local_cdf_df))) {
    num_bad_cdf = sum(is.na(local_cdf_df) | is.nan(local_cdf_df))
    cat("WARNING:", num_bad_cdf, "NaN/NA values in local_cdf_df at age", age, "\n")
    cat("  local_cdf_df range: [", min(local_cdf_df, na.rm=TRUE), ",", max(local_cdf_df, na.rm=TRUE), "]\n")
    # Check if cumulative hazard has extreme values
    cat("  cum_hazard_df range: [", min(cum_hazard_df, na.rm=TRUE), ",", max(cum_hazard_df, na.rm=TRUE), "]\n")
  }

  # DIAGNOSTIC: Check weights
  if(any(is.na(weights)) | any(is.nan(weights))) {
    num_bad_weights = sum(is.na(weights) | is.nan(weights))
    cat("WARNING:", num_bad_weights, "NaN/NA values in weights at age", age, "\n")
    cat("  log_denom range: [", min(log_denom, na.rm=TRUE), ",", max(log_denom, na.rm=TRUE), "]\n")
  }

  # Calculate weighted product
  weighted_cdf = weights * local_cdf_df

  # CRITICAL FIX: Replace NaN/NA in weighted_cdf with 0 (no contribution to death prob)
  if(any(is.na(weighted_cdf)) | any(is.nan(weighted_cdf))) {
    num_bad_weighted = sum(is.na(weighted_cdf) | is.nan(weighted_cdf))
    cat("WARNING:", num_bad_weighted, "NaN/NA in weighted_cdf at age", age, "- replacing with 0\n")
    weighted_cdf[is.na(weighted_cdf) | is.nan(weighted_cdf)] = 0
  }

  # Calculate death probability
  death_prob = rowSums(weighted_cdf, na.rm = TRUE)

  # CRITICAL FIX: Replace NaN/NA in death_prob with 1 (assume death for numerical instability)
  if(any(is.na(death_prob)) | any(is.nan(death_prob))) {
    num_nan_death = sum(is.na(death_prob) | is.nan(death_prob))
    cat("WARNING:", num_nan_death, "NaN/NA in death_prob at age", age, "- treating as death (prob=1)\n")
    death_prob[is.na(death_prob) | is.nan(death_prob)] = 1.0
  }

  # Clamp death probabilities to [0, 1]
  if(any(death_prob > 1, na.rm=TRUE)) {
    num_out = sum(death_prob > 1, na.rm=TRUE)
    cat("WARNING:", num_out, "subjects with death prob > 1 at age", age, "- clamping to 1\n")
  }
  death_prob = pmin(pmax(death_prob, 0), 1)

  # This is now P(die in interval [start_age, age] | survived to start_age, covariates)
  # So survival probability is 1 - P(die)
  surv_vec = 1 - death_prob


  return(surv_vec)


}





# check_compute_surv = compute_surv_age_grid(
#                      MCdata = cbind(rep(1,100),
#                               check_sample_L0_bin_single$samples,
#                               check2_sample_L0_cont1$samples,
#                               check2_sample_L0_cont2$samples),
#                      MCdensity = check_sample_Mt$density_df,
#                      BNPModels_df = post_samples_model_fit_df,
#                      age_grid = knots,                           
#                      num_MC_samples = 100,   
#                      N =10,
#                      M = 4,
#                      #num_lambda0_piecewise_exp_model_intervals_B,  
#                      lambda0_piecewise_exp_model_disjoint_intervals_vec = v_b,  
#                      num_beta_Cox_model_param = 3, # should be length(coxPH_coeff_Ti)           
#                      num_lambda_b_param = B,
#                      age_grid_index = 2,                     
#                      it = 55                                  
# )










  











########################################################################################
######.............Function for MC integration (No Competing Event).............########
######.................. CORRECTED TO MATCH ALGORITHM 1 IN PAPER ................########
########################################################################################
#
# Algorithm 1 from the paper specifies the following order at each age a_k:
#   Step 2(d)(i): If subject alive at a_{k-1}:
#       - Sample L(a_k) under regime z_1(a_k)  [confounder under treatment regime]
#       - Sample M(a_k) under regime z_2(a_k)  [mediator under control regime for S_{z,z*}]
#   Step 2(d)(ii): Compute interval-specific survival p^c_{a_{k-1} -> a_k}
#                  conditional on z_1(a_k), L(a_k), M(a_k), L_0
#   Step 2(d)(iii): Update cumulative survival: S^c(a_k) = S^c(a_{k-1}) * p^c
#   Step 2(d)(iv): Generate survival indicator: s^c_{a_k} = Bernoulli(p^c)
#
#
########################################################################################

MCInteg <- function(var.type, # Vector of variable specifications for data.
                    BNPModels, #fitted BNP model parameter samples list
                    fixed.regime.trt, # A vector specifying the Exposure regime Z (z_1)
                    fixed.regime.control, # A vector specifying the Exposure regime Z_star (z_2)
                    age_grid,             # age grid at which longitudinal data predictions are made
                    piecewise_exp_model_disjoint_intervals_vec,
                    num_piecewise_lambda_b,         #B: num of lambda_b's
                    num_longitudinal_spline_coeffs, # num of coeffs (ETAs) in the longitudinal data model
                    J=10000, # Size of pseudo data (C* in Algorithm 1). Default is set to 10000.
                    Ndraws=1000, # Number of posterior draws (Q in Algorithm 1). Default is set to 1000.
                    num_outer_clusters,
                    num_inner_clusters,
                    num_Bin_L0,
                    num_Cont_L0,
                    ...
){

  n_L0 <- length(which(var.type=="L0")) # Number of baseline confounder variables INCLUDING the intercept
  n_Fi <- length(which(var.type=="Fi")) # Number of fixed (treatment) time points
  K <- length(age_grid)  # Number of age grid points

  # Validation checks
  if(!is.null(fixed.regime.trt)){
    if (length(fixed.regime.trt) != n_Fi) stop("Error: The number of fixed variables is not equal to the length of the fixed regime(s)")
  }

  if(!is.null(fixed.regime.control)){
    if (length(fixed.regime.control) != n_Fi) stop("Error: The number of fixed variables is not equal to the length of the fixed regime(s)")
  }

  ########################################################
  ## Create matrix to store the output: S_{z1,z2}(a_k) for each age and posterior draw
  S_zzstar_mat <- matrix(nrow = K, ncol = Ndraws)

  ########################################################
  ## Main loop over posterior draws (Step 3 in Algorithm 1)
  for(it in 1:Ndraws) {

    intercept = rep(1, J)

    # Pre-compute spline basis for all ages in the grid
    age_grid_spline_basis = compute_age_grid_spline_basis(age_grid, knots)

    #############################################################
    # Step 2(b): Sample random effects ONCE per posterior iteration
    # These are subject-specific and remain constant across ages
    #############################################################
    # No random intercepts — use zero vectors
    bi_M_vec = rep(0, J)
    bi_L_vec = rep(0, J)
    bi_Z_vec = rep(0, J)

    #############################################################
    # Step 2(a): Sample baseline covariates L_0 from the EDPM mixture
    # USING LOG-DENSITIES for numerical stability
    #############################################################
    # Initialize with zeros (log of 1) instead of ones
    log_density_sum_df = matrix(0, nrow = J, ncol = num_outer_clusters * num_inner_clusters)

    EDPM_cluster_component_number = compute_EDPM_cluster_component_number(
      BNPModels_df = BNPModels,
      num_MC_samples = J,
      N = num_outer_clusters,
      M = num_inner_clusters,
      it = it
    )

    # Sample binary baseline confounders
    if(num_Bin_L0 == 1){
      L0_bin_sampled_vec_iter = sample_L0_bin_single(
        MCdensity = NULL,
        BNPModels_df = BNPModels,
        EDPM_cluster_component_number_df = EDPM_cluster_component_number,
        num_MC_samples = J,
        N = num_outer_clusters,
        M = num_inner_clusters,
        it = it)
      L0_data = cbind(intercept, L0_bin_sampled_vec_iter$samples)
      # ADD log-densities (convert from raw density to log)
      log_density_sum_df = log_density_sum_df + safe_log(L0_bin_sampled_vec_iter$density_df)

    } else if(num_Bin_L0 > 1){
      L0_bin_sampled_mat_iter = NULL
      for (k in 1:num_Bin_L0){
        L0_bin_sampled_vec_iter_k = sample_L0_bin_multiple(
          MCdensity = exp(log_density_sum_df),  # These L0 functions still use raw density
          BNPModels_df = BNPModels,
          EDPM_cluster_component_number_df = EDPM_cluster_component_number,
          num_MC_samples = J,
          N = num_outer_clusters,
          M = num_inner_clusters,
          L0_bin_number = k,
          it = it)
        L0_bin_sampled_mat_iter = cbind(L0_bin_sampled_mat_iter,
                                        L0_bin_sampled_vec_iter_k$samples)
        # ADD log-densities
        log_density_sum_df = log_density_sum_df + safe_log(L0_bin_sampled_vec_iter_k$density_df)
      }
      L0_data = cbind(intercept, L0_bin_sampled_mat_iter)
    }

    # Sample continuous baseline confounders
    if(num_Cont_L0 == 1){
      L0_cont_sampled_vec_iter = sample_L0_cont_single(
        MCdensity = exp(log_density_sum_df),  # Convert back for L0 functions
        BNPModels_df = BNPModels,
        EDPM_cluster_component_number_df = EDPM_cluster_component_number,
        num_MC_samples = J,
        N = num_outer_clusters,
        M = num_inner_clusters,
        number_of_L0_bin = num_Bin_L0,
        it = it)
      L0_data = cbind(L0_data, L0_cont_sampled_vec_iter$samples)
      # ADD log-densities
      log_density_sum_df = log_density_sum_df + safe_log(L0_cont_sampled_vec_iter$density_df)

    } else if(num_Cont_L0 > 1){
      L0_cont_sampled_mat_iter = NULL
      for (k in 1:num_Cont_L0){
        L0_cont_sampled_vec_iter_k = sample_L0_cont_multiple(
          MCdensity = exp(log_density_sum_df),  # Convert back for L0 functions
          BNPModels_df = BNPModels,
          EDPM_cluster_component_number_df = EDPM_cluster_component_number,
          num_MC_samples = J,
          N = num_outer_clusters,
          M = num_inner_clusters,
          L0_cont_number = k,
          number_of_L0_bin = num_Bin_L0,
          it = it)
        L0_cont_sampled_mat_iter = cbind(L0_cont_sampled_mat_iter,
                                         L0_cont_sampled_vec_iter_k$samples)
        # ADD log-densities
        log_density_sum_df = log_density_sum_df + safe_log(L0_cont_sampled_vec_iter_k$density_df)
      }
      L0_data = cbind(L0_data, L0_cont_sampled_mat_iter)
    }

    #############################################################
    # Step 2(c): Initialize survival indicators and cumulative survival
    # s^c_{a_0} = 1 and S^c(a_0) = 1 for all MC samples
    #############################################################
    cumulative_survival_prob = rep(1.0, J)  # S^c(a_0) = 1
    alive_indicator = rep(TRUE, J)          # s^c_{a_0} = 1
    previous_age_value = 0                  # a_0 = 0

    # Initialize LOG-density sums for two regimes (now using log-space!)
    log_density_sum_trt = log_density_sum_df      # For regime z_1
    log_density_sum_control = log_density_sum_df  # For regime z_2

    #############################################################
    # Step 2(d): Sequential loop over age grid k = 1, ..., K
    #############################################################
    age_grid_index = 0

    for (j in (n_L0 + 1):length(var.type)) {

      #############################################################
      # STEP 2(d)(i) PART 1: At var.type "Fi", we are at a new age point
      # First, update Z_t density (treatment assignment density)
      #############################################################
      if(var.type[j] == "Fi") {
        age_grid_index = age_grid_index + 1

        num_currently_alive = sum(alive_indicator)
        if(num_currently_alive == 0) {
          cat("WARNING: All subjects died before age ", age_grid[age_grid_index], "\n")
          # Fill remaining ages with 0 survival
          for(remaining_k in age_grid_index:K) {
            S_zzstar_mat[remaining_k, it] = 0
          }
          break
        }

        # Compute Z_t LOG-density under both regimes (now returns log-densities)
        Zt_log_density_trt = get_Zt_density_df(
          x = rep(fixed.regime.trt[age_grid_index], num_currently_alive),
          MCdata = L0_data[alive_indicator, , drop = FALSE],
          BNPModels_df = BNPModels,
          age_grid_spline_basis = age_grid_spline_basis,
          bi_Z_vec = bi_Z_vec[alive_indicator],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          num_theta_param = n_L0,
          num_eta_param = num_longitudinal_spline_coeffs,
          age_grid_index = age_grid_index,
          it = it,
          return_log = TRUE)

        Zt_log_density_control = get_Zt_density_df(
          x = rep(fixed.regime.control[age_grid_index], num_currently_alive),
          MCdata = L0_data[alive_indicator, , drop = FALSE],
          BNPModels_df = BNPModels,
          age_grid_spline_basis = age_grid_spline_basis,
          bi_Z_vec = bi_Z_vec[alive_indicator],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          num_theta_param = n_L0,
          num_eta_param = num_longitudinal_spline_coeffs,
          age_grid_index = age_grid_index,
          it = it,
          return_log = TRUE)

        # ADD log-densities (instead of multiplying)
        log_density_sum_trt[alive_indicator, ] =
          log_density_sum_trt[alive_indicator, , drop = FALSE] + Zt_log_density_trt
        log_density_sum_control[alive_indicator, ] =
          log_density_sum_control[alive_indicator, , drop = FALSE] + Zt_log_density_control
      }

      #############################################################
      # STEP 2(d)(i) PART 2: Sample L(a_k) under regime z_1(a_k)
      # "For regime Z(a_k) = z_1(a_k), sample L(a_k)"
      #############################################################
      else if(var.type[j] == "Lt") {
        num_currently_alive = sum(alive_indicator)
        if(num_currently_alive == 0) break

        # Sample L_t under TREATMENT regime (z_1)
        # Now passes LOG-densities and receives LOG-densities back
        Lt_sampled_vec_iter_trt = sample_binary_Lt(
          MCdata = L0_data[alive_indicator, , drop = FALSE],
          MClogdensity = as.matrix(log_density_sum_trt[alive_indicator, , drop = FALSE]),
          BNPModels_df = BNPModels,
          age_grid_spline_basis = age_grid_spline_basis,
          bi_L_vec = bi_L_vec[alive_indicator],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          num_theta_param = n_L0,
          num_eta_param = num_longitudinal_spline_coeffs,
          age_grid_index = age_grid_index,
          it = it)

        Lt_sampled_vec_iter_control = sample_binary_Lt(
          MCdata = L0_data[alive_indicator, , drop = FALSE],
          MClogdensity = as.matrix(log_density_sum_control[alive_indicator, , drop = FALSE]),
          BNPModels_df = BNPModels,
          age_grid_spline_basis = age_grid_spline_basis,
          bi_L_vec = bi_L_vec[alive_indicator],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          num_theta_param = n_L0,
          num_eta_param = num_longitudinal_spline_coeffs,
          age_grid_index = age_grid_index,
          it = it)

        # ADD log-densities (instead of multiplying)
        log_density_sum_trt[alive_indicator, ] =
          log_density_sum_trt[alive_indicator, , drop = FALSE] + Lt_sampled_vec_iter_trt$log_density_df
        log_density_sum_control[alive_indicator, ] =
          log_density_sum_control[alive_indicator, , drop = FALSE] + Lt_sampled_vec_iter_control$log_density_df
      }

      #############################################################
      # STEP 2(d)(i) PART 3: Sample M(a_k) under regime z_2(a_k)
      # "For regime Z(a_k) = z_2(a_k), sample M(a_k)"
      # Then compute survival and update cumulative survival
      #############################################################
      else if(var.type[j] == "Mt") {
        num_currently_alive = sum(alive_indicator)
        if(num_currently_alive == 0) break

        # Sample M_t under CONTROL regime (z_2)
        # Now passes LOG-densities and receives LOG-densities back
        Mt_sampled_vec_iter_control = sample_continuous_Mt(
          MCdata = L0_data[alive_indicator, , drop = FALSE],
          MClogdensity = as.matrix(log_density_sum_control[alive_indicator, , drop = FALSE]),
          BNPModels_df = BNPModels,
          age_grid_spline_basis = age_grid_spline_basis,
          bi_M_vec = bi_M_vec[alive_indicator],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          num_theta_param = n_L0,
          num_eta_param = num_longitudinal_spline_coeffs,
          age_grid_index = age_grid_index,
          it = it)

        # ADD log-densities (instead of multiplying)
        log_density_sum_trt[alive_indicator, ] =
          log_density_sum_trt[alive_indicator, , drop = FALSE] + Mt_sampled_vec_iter_control$log_density_df
        log_density_sum_control[alive_indicator, ] =
          log_density_sum_control[alive_indicator, , drop = FALSE] + Mt_sampled_vec_iter_control$log_density_df

        #############################################################
        # STEP 2(d)(ii): Compute interval-specific survival probability
        # p^c_{a_{k-1} -> a_k} = Pr(T >= a_k | T >= a_{k-1}, z_1(a_k), L(a_k), M(a_k), L_0)
        #
        # CRITICAL: Survival depends on L_0, current L_t, and current M_t
        # Build the covariate matrix for survival computation
        #############################################################

        # Build covariate matrix for survival: [L_0 (without intercept)]
        MC_Data_for_surv = L0_data[alive_indicator, 2:ncol(L0_data), drop = FALSE]

        # Compute P(survive from a_{k-1} to a_k | covariates, alive at a_{k-1})
        # Now using LOG-densities
        conditional_surv_prob_alive = compute_surv_age_grid(
          MCdata = MC_Data_for_surv,
          MClogdensity = as.matrix(log_density_sum_trt[alive_indicator, , drop = FALSE]),
          BNPModels_df = BNPModels,
          age_grid = age_grid,
          age_grid_index = age_grid_index,
          previous_age = previous_age_value,
          age = age_grid[age_grid_index],
          num_MC_samples = num_currently_alive,
          N = num_outer_clusters,
          M = num_inner_clusters,
          lambda0_piecewise_exp_model_disjoint_intervals_vec = piecewise_exp_model_disjoint_intervals_vec,
          num_beta_Cox_model_param = ncol(MC_Data_for_surv),
          num_lambda_b_param = num_piecewise_lambda_b,
          it = it)

        # Handle NaN/NA values
        if(any(is.na(conditional_surv_prob_alive) | is.nan(conditional_surv_prob_alive))) {
          num_bad = sum(is.na(conditional_surv_prob_alive) | is.nan(conditional_surv_prob_alive))
          cat("WARNING:", num_bad, "NaN/NA survival probs at age", age_grid[age_grid_index],
              "- treating as deaths\n")
          conditional_surv_prob_alive[is.na(conditional_surv_prob_alive) |
                                        is.nan(conditional_surv_prob_alive)] = 0
        }

        # Clamp survival probabilities to [0,1]
        conditional_surv_prob_alive = pmin(pmax(conditional_surv_prob_alive, 0), 1)

        #############################################################
        # STEP 2(d)(iii): Update cumulative survival probability
        # S^c(a_k) = S^c(a_{k-1}) * p^c_{a_{k-1} -> a_k}
        #############################################################
        cumulative_survival_prob[alive_indicator] =
          cumulative_survival_prob[alive_indicator] * conditional_surv_prob_alive

        #############################################################
        # STEP 2(d)(iv): Generate survival indicator
        # s^c_{a_k} = Bernoulli(p^c_{a_{k-1} -> a_k})
        #############################################################
        surv_hat_vec_alive = rbinom(num_currently_alive, 1, conditional_surv_prob_alive)

        # Handle NAs in survival indicator
        if(any(is.na(surv_hat_vec_alive))) {
          cat("WARNING:", sum(is.na(surv_hat_vec_alive)), "NAs in survival indicator - treating as deaths\n")
          surv_hat_vec_alive[is.na(surv_hat_vec_alive)] = 0
        }

        # Update alive indicator: those who die (s^c_{a_k} = 0) are no longer alive
        alive_indices = which(alive_indicator)
        newly_dead = alive_indices[surv_hat_vec_alive == 0]
        if(length(newly_dead) > 0) {
          alive_indicator[newly_dead] = FALSE
          cumulative_survival_prob[newly_dead] = 0  # Dead subjects have S^c = 0
        }

        # Update previous_age for next interval
        previous_age_value = age_grid[age_grid_index]

        #############################################################
        # STEP 2(e): Store the mean survival probability at this age
        # S_{z1,z2}^{(B+q)}(a_K) = (1/C*) * sum_{c=1}^{C*} S^c(a_K)
        #############################################################
        S_zzstar_mat[age_grid_index, it] = mean(cumulative_survival_prob)
      }
    }
  }

  return(S_zzstar_mat)
}




















compute_IDE = function(S_10, S_00){
  return(S_10 - S_00)
}

compute_IIE = function(S_11, S_10){
  return(S_11 - S_10)
}




compute_total_effects = function(S_11, S_00){
  return(S_11 - S_00)
}





# calculate_95bayesian_credible_interval <- function(data) {
#   cat("Posterior Means: \n")
#   cred_int = function(data_row){
#     posterior_samples <- data_row
#     posterior_means <- as.numeric(format(round(mean(posterior_samples) , 4), nsmall = 4))
#     print(posterior_means)
#     quantiles <- quantile(posterior_samples, c(0.025, 0.975))
#     interval <- as.numeric(format(round(quantiles, 4), nsmall = 4))
#     return(interval)
#   }
#   
#   return_mat = apply(data,1,cred_int)
#   return(t(return_mat))
#   
# }

# Updated function: processes entire matrix (ages × iterations)
# Returns data frame with age-specific posterior summaries
calculate_95bayesian_credible_interval  = function(effect_matrix, age_grid){
    # effect_matrix: rows = ages, columns = posterior iterations
    # age_grid: vector of ages corresponding to rows

    n_ages = nrow(effect_matrix)

    # Initialize result data frame
    result_df = data.frame(
      Age = age_grid,
      Posterior_Mean = numeric(n_ages),
      Posterior_Median = numeric(n_ages),
      Lower_95CI = numeric(n_ages),
      Upper_95CI = numeric(n_ages)
    )

    # Compute summaries for each age (row)
    for(i in 1:n_ages) {
      posterior_samples = as.numeric(effect_matrix[i, ])

      result_df$Posterior_Mean[i] = round(mean(posterior_samples), 4)
      result_df$Posterior_Median[i] = round(median(posterior_samples), 4)

      quantiles = quantile(posterior_samples, c(0.025, 0.975))
      result_df$Lower_95CI[i] = round(quantiles[1], 4)
      result_df$Upper_95CI[i] = round(quantiles[2], 4)
    }

    return(result_df)
  }
  

  


library(tidyr)

plot_ConfInt <-function(conf_int_mat) { 
  conf_int_df = data.frame(conf_int_mat)
  conf_int_df$CI <- 1:nrow(conf_int_df)
  ci_long <- gather(conf_int_df, key = "Bound", value = "Value", -CI)
  ggplot(ci_long, aes(x = CI, ymin = Value, ymax = Value, color = Bound )) +
    geom_errorbar(width = 0.2)+
    labs(x = "Visits", y = "Confidence/Credible Intervals")+
    scale_color_manual(values = c("lower" = "red", "upper" = "blue")) +
    theme_minimal()
  
}




















## Function calls



#################################################################################
#...................FUNCTION CALL................................#



# Define the age grid for G-computation (ages at which to compute causal effects)
input_age_grid = c(50, 55, 60, 65, 70, 75)

# Create input_varType1 dynamically based on num_Bin_L0 and num_Cont_L0
# Structure: 1 intercept + num_Bin_L0 binary + num_Cont_L0 continuous + longitudinal (Fi, Lt, Mt)
# Note: longitudinal variables repeat for each age in input_age_grid
input_varType1 = c(rep("L0", 1 + num_Bin_L0_fit + num_Cont_L0_fit),
                   rep(c("Fi", "Lt", "Mt"), length(input_age_grid)))



# S(z=1, z*=0): Survival under treatment with mediator under control
S_zzstar = MCInteg(var.type = input_varType1,
                   BNPModels = post_samples_model_fit_df,
                   fixed.regime.trt = rep(1, length(input_age_grid)),
                   fixed.regime.control = rep(0, length(input_age_grid)),
                   age_grid = input_age_grid,
                   piecewise_exp_model_disjoint_intervals_vec = v_b_fit,
                   num_piecewise_lambda_b = B_fit,
                   num_longitudinal_spline_coeffs = length(knots),
                   J = 10000,
                   Ndraws = 1000,
                   num_outer_clusters = num_outer_cluster_N_fit,
                   num_inner_clusters = num_inner_cluster_M_fit,
                   num_Bin_L0 = num_Bin_L0_fit,
                   num_Cont_L0 = num_Cont_L0_fit)



# S(z=1, z*=1): Survival under treatment with mediator under treatment
S_zz = MCInteg(var.type = input_varType1,
               BNPModels = post_samples_model_fit_df,
               fixed.regime.trt = rep(1, length(input_age_grid)),
               fixed.regime.control = rep(1, length(input_age_grid)),
               age_grid = input_age_grid,
               piecewise_exp_model_disjoint_intervals_vec = v_b_fit,
               num_piecewise_lambda_b = B_fit,
               num_longitudinal_spline_coeffs = length(knots),
               J = 10000,
               Ndraws = 1000,
               num_outer_clusters = num_outer_cluster_N_fit,
               num_inner_clusters = num_inner_cluster_M_fit,
               num_Bin_L0 = num_Bin_L0_fit,
               num_Cont_L0 = num_Cont_L0_fit)





# S(z*=0, z*=0): Survival under control with mediator under control
S_zstarzstar = MCInteg(var.type = input_varType1,
                       BNPModels = post_samples_model_fit_df,
                       fixed.regime.trt = rep(0, length(input_age_grid)),
                       fixed.regime.control = rep(0, length(input_age_grid)),
                       age_grid = input_age_grid,
                       piecewise_exp_model_disjoint_intervals_vec = v_b_fit,
                       num_piecewise_lambda_b = B_fit,
                       num_longitudinal_spline_coeffs = length(knots),
                       J = 10000,
                       Ndraws = 1000,
                       num_outer_clusters = num_outer_cluster_N_fit,
                       num_inner_clusters = num_inner_cluster_M_fit,
                       num_Bin_L0 = num_Bin_L0_fit,
                       num_Cont_L0 = num_Cont_L0_fit)









### Survival Probability Posterior Means Table

# Calculate posterior means for S_zzstar, S_zz, and S_zstarzstar at each age
S_zzstar_means <- apply(S_zzstar, 1, mean)
S_zz_means <- apply(S_zz, 1, mean)
S_zstarzstar_means <- apply(S_zstarzstar, 1, mean)

# Create summary table
survival_probs_table <- data.frame(
  Age = input_age_grid,
  S_zzstar = round(S_zzstar_means, 4),
  S_zz = round(S_zz_means, 4),
  S_zstarzstar = round(S_zstarzstar_means, 4)
)

# Display table
cat("\n=== Survival Probability Posterior Means by Age ===\n")
print(survival_probs_table)

# Display with kable for nicer formatting
library(knitr)
kable(survival_probs_table,
      caption = "Posterior Means of Survival Probabilities by Age",
      col.names = c("Age", "S(z,z*)", "S(z,z)", "S(z*,z*)"))





### Direct Effects PIDE

IDE = compute_IDE(S_zzstar, S_zstarzstar)
head(as.data.frame(IDE[,1:10]))
IDE_CI = calculate_95bayesian_credible_interval(IDE, input_age_grid)
IDE_CI
cat("The posterior proportion of IDE < 0 is: ",mean(IDE<0), "\n" )


 



### Indirect Effects PJIIE

IIE = compute_IIE(S_zz, S_zzstar)
head(as.data.frame(IIE[,1:10]))
IIE_CI = calculate_95bayesian_credible_interval(IIE, input_age_grid)
IIE_CI
cat("The posterior proportion of PJIIE < 0 is: ",mean(IIE<0), "\n" )






### Total Effects PCE

TE = compute_total_effects(S_zz, S_zstarzstar)
head(as.data.frame(TE[,1:10]))
TE_CI = calculate_95bayesian_credible_interval(TE, input_age_grid)
TE_CI
cat("The posterior proportion of PCE < 0 is: ",mean(TE<0), "\n" )
































#######################################################################################
#####################Save results######################################################
#######################################################################################

# Extract age indices from input_age_grid = c(50, 55, 60, 65, 70, 75)
# G-computation is performed at 6 ages, but we only save results for ages 55, 65, 75
# Row indices: Age 50 = 1, Age 55 = 2, Age 60 = 3, Age 65 = 4, Age 70 = 5, Age 75 = 6
age_55_idx = which(input_age_grid == 55)  # returns 2
age_65_idx = which(input_age_grid == 65)  # returns 4
age_75_idx = which(input_age_grid == 75)  # returns 6

# Extract credible intervals for each age
# IDE_CI, IIE_CI, and TE_CI are data frames with columns: Age, Posterior_Mean, Posterior_Median, Lower_95CI, Upper_95CI

# Age 55 results
IDE_Age55 = IDE_CI[age_55_idx, ]
IIE_Age55 = IIE_CI[age_55_idx, ]
TE_Age55 = TE_CI[age_55_idx, ]

# Age 65 results
IDE_Age65 = IDE_CI[age_65_idx, ]
IIE_Age65 = IIE_CI[age_65_idx, ]
TE_Age65 = TE_CI[age_65_idx, ]

# Age 75 results
IDE_Age75 = IDE_CI[age_75_idx, ]
IIE_Age75 = IIE_CI[age_75_idx, ]
TE_Age75 = TE_CI[age_75_idx, ]

# Compute credible intervals for potential survival outcomes
S_zzstar_CI = calculate_95bayesian_credible_interval(S_zzstar, input_age_grid)
S_zz_CI = calculate_95bayesian_credible_interval(S_zz, input_age_grid)
S_zstarzstar_CI = calculate_95bayesian_credible_interval(S_zstarzstar, input_age_grid)

cat("\n=== Potential Survival Outcome Posterior Summaries ===\n")
cat("S(z,z*) CIs:\n"); print(S_zzstar_CI)
cat("S(z,z) CIs:\n"); print(S_zz_CI)
cat("S(z*,z*) CIs:\n"); print(S_zstarzstar_CI)

# Extract survival outcome results at ages 55, 65, 75
S_zzstar_Age55 = S_zzstar_CI[age_55_idx, ]
S_zz_Age55 = S_zz_CI[age_55_idx, ]
S_zstarzstar_Age55 = S_zstarzstar_CI[age_55_idx, ]

S_zzstar_Age65 = S_zzstar_CI[age_65_idx, ]
S_zz_Age65 = S_zz_CI[age_65_idx, ]
S_zstarzstar_Age65 = S_zstarzstar_CI[age_65_idx, ]

S_zzstar_Age75 = S_zzstar_CI[age_75_idx, ]
S_zz_Age75 = S_zz_CI[age_75_idx, ]
S_zstarzstar_Age75 = S_zstarzstar_CI[age_75_idx, ]
















#-------------------------------------------------------------------------------------------------------------------#
#--------------------------------WRITE RESULTS ON A DF--------------------------------------------------------------#

# Create data frame matching the expected column structure from txt.title
# Columns: run_ID, IDE_Age55_post_mean, IDE_Age55_lowerCI, IDE_Age55_upperCI,
#          IIE_Age55_post_mean, IIE_Age55_lowerCI, IIE_Age55_upperCI,
#          TE_Age55_post_mean, TE_Age55_lowerCI, TE_Age55_upperCI,
#          IDE_Age65_post_mean, IDE_Age65_lowerCI, IDE_Age65_upperCI, ...
#          (same pattern for Age65 and Age75)

allinfo <- data.frame(
  run_ID = run_ID,

  # Age 55 results
  IDE_Age55_post_mean = IDE_Age55$Posterior_Mean,
  IDE_Age55_lowerCI   = IDE_Age55$Lower_95CI,
  IDE_Age55_upperCI   = IDE_Age55$Upper_95CI,

  IIE_Age55_post_mean = IIE_Age55$Posterior_Mean,
  IIE_Age55_lowerCI   = IIE_Age55$Lower_95CI,
  IIE_Age55_upperCI   = IIE_Age55$Upper_95CI,

  TE_Age55_post_mean  = TE_Age55$Posterior_Mean,
  TE_Age55_lowerCI    = TE_Age55$Lower_95CI,
  TE_Age55_upperCI    = TE_Age55$Upper_95CI,

  # Age 65 results
  IDE_Age65_post_mean = IDE_Age65$Posterior_Mean,
  IDE_Age65_lowerCI   = IDE_Age65$Lower_95CI,
  IDE_Age65_upperCI   = IDE_Age65$Upper_95CI,

  IIE_Age65_post_mean = IIE_Age65$Posterior_Mean,
  IIE_Age65_lowerCI   = IIE_Age65$Lower_95CI,
  IIE_Age65_upperCI   = IIE_Age65$Upper_95CI,

  TE_Age65_post_mean  = TE_Age65$Posterior_Mean,
  TE_Age65_lowerCI    = TE_Age65$Lower_95CI,
  TE_Age65_upperCI    = TE_Age65$Upper_95CI,

  # Age 75 results
  IDE_Age75_post_mean = IDE_Age75$Posterior_Mean,
  IDE_Age75_lowerCI   = IDE_Age75$Lower_95CI,
  IDE_Age75_upperCI   = IDE_Age75$Upper_95CI,

  IIE_Age75_post_mean = IIE_Age75$Posterior_Mean,
  IIE_Age75_lowerCI   = IIE_Age75$Lower_95CI,
  IIE_Age75_upperCI   = IIE_Age75$Upper_95CI,

  TE_Age75_post_mean  = TE_Age75$Posterior_Mean,
  TE_Age75_lowerCI    = TE_Age75$Lower_95CI,
  TE_Age75_upperCI    = TE_Age75$Upper_95CI,

  Szzstar_Age55_post_mean    = S_zzstar_Age55$Posterior_Mean,
  Szzstar_Age55_lowerCI      = S_zzstar_Age55$Lower_95CI,
  Szzstar_Age55_upperCI      = S_zzstar_Age55$Upper_95CI,
  Szz_Age55_post_mean        = S_zz_Age55$Posterior_Mean,
  Szz_Age55_lowerCI          = S_zz_Age55$Lower_95CI,
  Szz_Age55_upperCI          = S_zz_Age55$Upper_95CI,
  Szstarzstar_Age55_post_mean = S_zstarzstar_Age55$Posterior_Mean,
  Szstarzstar_Age55_lowerCI   = S_zstarzstar_Age55$Lower_95CI,
  Szstarzstar_Age55_upperCI   = S_zstarzstar_Age55$Upper_95CI,

  Szzstar_Age65_post_mean    = S_zzstar_Age65$Posterior_Mean,
  Szzstar_Age65_lowerCI      = S_zzstar_Age65$Lower_95CI,
  Szzstar_Age65_upperCI      = S_zzstar_Age65$Upper_95CI,
  Szz_Age65_post_mean        = S_zz_Age65$Posterior_Mean,
  Szz_Age65_lowerCI          = S_zz_Age65$Lower_95CI,
  Szz_Age65_upperCI          = S_zz_Age65$Upper_95CI,
  Szstarzstar_Age65_post_mean = S_zstarzstar_Age65$Posterior_Mean,
  Szstarzstar_Age65_lowerCI   = S_zstarzstar_Age65$Lower_95CI,
  Szstarzstar_Age65_upperCI   = S_zstarzstar_Age65$Upper_95CI,

  Szzstar_Age75_post_mean    = S_zzstar_Age75$Posterior_Mean,
  Szzstar_Age75_lowerCI      = S_zzstar_Age75$Lower_95CI,
  Szzstar_Age75_upperCI      = S_zzstar_Age75$Upper_95CI,
  Szz_Age75_post_mean        = S_zz_Age75$Posterior_Mean,
  Szz_Age75_lowerCI          = S_zz_Age75$Lower_95CI,
  Szz_Age75_upperCI          = S_zz_Age75$Upper_95CI,
  Szstarzstar_Age75_post_mean = S_zstarzstar_Age75$Posterior_Mean,
  Szstarzstar_Age75_lowerCI   = S_zstarzstar_Age75$Lower_95CI,
  Szstarzstar_Age75_upperCI   = S_zstarzstar_Age75$Upper_95CI
)



write.table(allinfo, file = txt.title, sep = "\t", row.names = FALSE, col.names = FALSE, append = TRUE)
#save(allinfo, file = txt.title)
# rm(list="IDE")
# rm(list="IIE")
# rm(list="Total_Effects")
# rm(list="cred_int_IDE")
# rm(list="cred_int_IIE")
# rm(list="cred_int_TE")
gc()





#-------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------------#













#-------------------------------------------------------------------------------------------------------------------#
#-------------------------------------------------------------------------------------------------------------------#