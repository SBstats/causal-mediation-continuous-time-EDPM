# =====================================================================
# EDPM_model_fit.R
#
# Fit the proposed enriched Dirichlet process mixture (EDPM) joint model to the ARIC
# hypertensive-at-baseline cohort, save the retained posterior samples,
# and produce MCMC trace plots for diagnostic inspection.
#
# Inputs:
#   - ARIC_2025.txt (ARIC dataset, not redistributed; place in this folder)
#
# Outputs (written to the working directory):
#   - posterior_samples_EDPM_HypAtBasePopn_N10M4.RDS
#       Retained posterior samples (4 chains, 1,000 draws total) consumed
#       by EDPM_G-comp.Rmd for the g-computation step.
#   - traceplot_post_log_density.png
#   - traceplot_ksi_r.pdf, traceplot_ksi_sr_ALL.pdf
#   - traceplot_beta_Ti_ALL.pdf, traceplot_lambda_b_ALL.pdf
#   - traceplot_sigma_sq_M_t_ALL.pdf, traceplot_alpha_thet.pdf
#   - traceplots_theta_{Z,L,M}_t_ALL.pdf
#   - traceplots_eta_{Z,L,M}_t_ALL.pdf
#
# MCMC settings: 4 chains x 20,000 iterations,
# 17,500 burn-in, thinning every 10th draw -> Q = 1,000 retained samples.
# EDPM truncation: outer N = 10, inner M = 4. Spline knots placed at
# ages 40, 45, 50, 55, 60, 65, 70, 75, 80, 85.
# =====================================================================

###############################################################################
## Load libraries and data
###############################################################################
set.seed(1234)
library(sets)
library(coda)
library(haven)
library(plyr) 
library(tidyverse)
library(nlme) 
library(lme4)
library(dplyr)
library(data.table)
library(car)
library(ggplot2)
library(gridExtra)
library(bayesplot)

library(nimble, warn.conflicts = FALSE)

# Enable Nimble options for saving intermediates and verbose output
nimbleOptions(saveIntermediates = TRUE)  # Saves generated C++ code files
nimbleOptions(verbose = TRUE)           # Provides detailed compilation output

ARIC_DATA = read.delim("ARIC_2025.txt")

ARIC_workdf = data.frame(ARIC_DATA)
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





#------------------------------L0 matrix in long format-------------------

L0_df_long = data.frame(ID_FINAL = ARIC_workdf$ID_FINAL, 
                        intercept = rep(1,length(ARIC_workdf$ID_FINAL)),
                        SEX = ARIC_workdf$SEX,    # BINARY
                        RACE = ARIC_workdf$RACE,  # BINARY
                        EDU = ARIC_workdf$EDU,    # BINARY
                        SMOKE_STAUS_BIN = ARIC_workdf$SMOKE_STATUS_BIN, # this is longitudinal  # BINARY
                        AGE = ARIC_workdf$AGE, # this is longitudinal    #CONTINUOUS
                        BMI = ARIC_workdf$BMI, # this is longitudinal    #CONTINUOUS
                        GLUCOSE = ARIC_workdf$GLUCOSE, # this is longitudinal  #CONTINUOUS
                        TOT_HDL_CHL_RATIO_base = ARIC_workdf$TOT_HDL_CHL_RATIO) # this is longitudinal   #CONTINUOUS

head(L0_df_long)


#------------------------------L0 matrix in wide format-------------------

L0_df_wide = data.frame(ID_FINAL = ARIC_workdf_wide$ID_FINAL, 
                        intercept = rep(1,length(ARIC_workdf_wide$ID_FINAL)), 
                        SEX = ARIC_workdf_wide$SEX,             # BINARY
                        RACE = ARIC_workdf_wide$RACE,           # BINARY
                        EDU = ARIC_workdf_wide$EDU,             # BINARY
                        SMOKE_STAUS_BIN = ARIC_workdf_wide$SMOKE_STATUS_BIN_1, # BINARY
                        AGE = ARIC_workdf_wide$AGE_1,           # CONTINUOUS
                        BMI = ARIC_workdf_wide$BMI_1,           # CONTINUOUS
                        GLUCOSE = ARIC_workdf_wide$GLUCOSE_1,   # CONTINUOUS
                        TOT_HDL_CHL_RATIO_base =
                          ARIC_workdf_wide$TOT_HDL_CHL_RATIO_1  # CONTINUOUS
                        ) 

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





knots = c(40, 45, 50, 55, 60, 65, 70, 75, 80, 85)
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
num_Bin_L0 = 4
num_Cont_L0 = 4

# sample frequency of each Binary column of L0_df_wide
pr_theta_Bin_L0 = colMeans(L0_df_wide[,2:(num_Bin_L0+1)], na.rm = TRUE)
#pr_theta_Bin_L0 = as.numeric(colMeans(L0_df_wide[,2:(1+num_Bin_L0)], na.rm = TRUE))
# sample means of each Continuous column of L0_df_wide
#mu_theta_L0 = mean(L0_df_wide[,3], na.rm = TRUE)
mu_theta_L0 = as.numeric(colMeans(L0_df_wide[,(1+num_Bin_L0+1):ncol(L0_df_wide)], na.rm = TRUE))
# sample variances of each Continuous column of L0_df_wide
#sig_sq_theta_L0 = var(L0_df_wide[,3], na.rm = TRUE)
sig_sq_theta_L0 = as.numeric(apply(L0_df_wide[,(1+num_Bin_L0+1):ncol(L0_df_wide)],2, var, na.rm = TRUE))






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



code <- nimbleCode({
  logDens ~ dnorm(0, 1)    ## this distribution does not matter: only need to compute model sum-posterior-log-density
  
  # stick breaks outer layer
  # alpha_bet ~ dgamma(1, 1)
  for(i in 1:(N-1)){ #N=num outer layers
    breaks_r[i] ~ dbeta(1, alpha_bet)
  }
  breaks_r[N] <- 1  # Ensure the last stick-breaking weight closes the distribution
  # component prob outer layer
  ksi_r[1:N] <- stick_breaking(breaks_r[1:(N-1)])
  
  # stick breaks and component prob inner layer
  for(i in 1:N){
    # Prior for concentration parameter at inner (theta) level
    # Gamma(1, 1) is a standard weakly informative prior for DP concentration
    alpha_thet[i] ~ dgamma(1, 1)
    for (j in 1:(M-1)){
      breaks_sr[i,j] ~ dbeta(1, alpha_thet[i])
    }
    breaks_sr[i,M] <- 1  # Ensure the last stick-breaking weight closes the distribution
    ksi_sr[i,1:M] <- stick_breaking(breaks_sr[i,1:(M-1)])
  }
  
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
    
    
    for(j in 1:M){ #loop over inner cluster
      # inner cluster parameters
      ## baseline confounders paramters (each param a N*M matrix)
      
      for(k in 1: num_cont_L0){
        ### var param of continuous L0 (array sigma_sq_Cont_L0i)
        sigma_sq_Cont_L0i[i,j,k] ~ dinvgamma(shape = 3, scale = 2*sigSq_contL0_prior[k])
        ### mean param of continuous L0 (array mu_Cont_L0i) 
        mu_Cont_L0i[i,j,k] ~ dnorm(mean = mu_contL0_prior[k],
                                   sd = sqrt(sigSq_contL0_prior[k]))
      }
      for(k in 1:num_bin_L0){
        ### probability param of binary L0 (array pr_Bin_L0i) 
        pr_Bin_L0i[i,j,k] ~ dbeta(1, 1)
      }
      
      ### var param for mediator
      sigma_sq_M_t[i,j] ~ dinvgamma(shape = 3, scale = 2*sigma_sq_hat_M_t)
      
      
      for(k in 1:K){ #loop over baseline confounders
        
        ## treatment assignment mean parameters
        theta_Z_t[i,j,k] ~ dnorm(mean = mu_theta_Zt_prior[k],
                                 sd = sqrt(sigSq_theta_Zt_prior[k]))
        ## confounder mean parameters
        theta_L_t[i,j,k] ~ dnorm(mean = mu_theta_Lt_prior[k],
                                 sd = sqrt(sigSq_theta_Lt_prior[k]))
        
        ## mediator mean parameters
        theta_M_t[i,j,k] ~ dnorm(mean = mu_theta_Mt_prior[k],
                                 sd = sqrt(sigSq_theta_Mt_prior[k]))
        
        
        
      }
      
      for(k in 1:num_knots){
        ## treatment assignment spline parameters
        eta_Z_t[i,j,k] ~ dnorm(mean = mu_eta_Zt_prior[k],
                               sd = sqrt(sigSq_eta_Zt_prior[k]))
        ## confounder spline parameters
        eta_L_t[i,j,k] ~ dnorm(mean = mu_eta_Lt_prior[k],
                               sd = sqrt(sigSq_eta_Lt_prior[k]))
        
        ## mediator spline parameters
        eta_M_t[i,j,k] ~ dnorm(mean = mu_eta_Mt_prior[k],
                               sd = sqrt(sigSq_eta_Mt_prior[k]))
      }
      
    }
  }
  
  #random intercept variance
  bi_Z_sig_sq ~ dinvgamma(shape = 1, scale = 1)
  bi_L_sig_sq ~ dinvgamma(shape = 1, scale = 1)
  bi_M_sig_sq ~ dinvgamma(shape = 1, scale = 1)
  
  
  
  
  # likelihood
  for(i in 1:n) {
    # component numbers for this subject
    comp_num_outer[i] ~ dcat(ksi_r[1:N])
    comp_num_inner[i] ~ dcat(ksi_sr[comp_num_outer[i],1:M])
    
    #random intercepts
    bi_Z[i] ~ dnorm(0,sqrt(bi_Z_sig_sq))
    bi_L[i] ~ dnorm(0,sqrt(bi_L_sig_sq))
    bi_M[i] ~ dnorm(0,sqrt(bi_M_sig_sq))
    
    # Extract subject-specific spline basis
    # SOLUTION: Pre-extract spline basis to avoid dynamic indexing in likelihood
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
      L0_cont[i,k] ~ dnorm(mean = mu_Cont_L0i[comp_num_outer[i],comp_num_inner[i],k], 
                           sd = sqrt(sigma_sq_Cont_L0i[comp_num_outer[i],comp_num_inner[i],k]))
    }
    
    ## binary baseline confounder (4 at the moment)
    for(k in 1:num_bin_L0){
      L0_bin[i,k] ~ dbern(pr_Bin_L0i[comp_num_outer[i], comp_num_inner[i],k])
    }
    #L0_bin[i,1] ~ dbern(pr_Bin_L0i[comp_num_outer[i], comp_num_inner[i],1]) 
    
    
    fixed_time_mu_M[i] <-  inprod(theta_M_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                  L0_mat[i, 1:K]) + bi_M[i]
    fixed_time_mu_L[i] <- inprod(theta_L_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                 L0_mat[i, 1:K]) + bi_L[i]
    fixed_time_mu_Z[i] <- inprod(theta_Z_t[comp_num_outer[i], comp_num_inner[i], 1:K],
                                 L0_mat[i, 1:K]) + bi_Z[i]
    #max_aij <- age_landmarks_per_subj[i]-1
    
    
    ###########################################################
    # Likelihood for the longitudinal variables M, L, Z
    ###########################################################
    # Now using subject-indexed arrays (M_i, L_i, Z_i) to avoid dynamic indexing
    
    for (row in 1:age_landmarks_per_subj[i]) {
      # Mediator M (continuous): Normal distribution
      M_i[i, row] ~ dnorm(fixed_time_mu_M[i] +
                            inprod(eta_M_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                   B_i[i, row, 1:num_knots]),
                          sd = sqrt(sigma_sq_M_t[comp_num_outer[i], comp_num_inner[i]]))
      
      # Confounder L (binary): Bernoulli distribution
      L_i[i, row] ~ dbern(phi(fixed_time_mu_L[i] +
                                   inprod(eta_L_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                          B_i[i, row, 1:num_knots])))
      
      # Exposure Z (binary): Bernoulli distribution
      Z_i[i, row] ~ dbern(phi(fixed_time_mu_Z[i] +
                                   inprod(eta_Z_t[comp_num_outer[i], comp_num_inner[i], 1:num_knots],
                                          B_i[i, row, 1:num_knots])))
    }
    
  } 
  
  
})





num_outer_cluster_N = 10; num_inner_cluster_M = 4
pos = c(1,cumsum(age_landmarks_per_subj_vec)+1)
pos = pos[-length(pos)]




constants <- list(alpha_bet = 1,
                  #num_data_points = num_data_points, # total number of observed data (longitudinal)
                  n = num_subj,                      # number of subjects
                  #------------------------------------------------------------------
                  #-------------------Constants at the beta level--------------------
                  #------------------------------------------------------------------
                  N = num_outer_cluster_N,           #num of beta level params for trunc approx
                  #---------------------------Survival data--------------------------
                  B =  B,                            # num of disjoint time (age) intervals
                  lambda_star = 100,                 # tuning parameter for baseline hazard param prior
                  w_b = 1,                           # tuning parameter for baseline hazard param prior  
                  num_betaT = length(coxPH_coeff_Ti),# num of regression params in the PH model (no intercept) 
                  #------------------------------------------------------------------
                  #-------------------Constants at the theta level-------------------
                  #------------------------------------------------------------------ 
                  M = num_inner_cluster_M,           #num of theta level params for trunc approx
                  #------------------------------L0 data-----------------------------
                  K = ncol(L0_df_long),              # num of baseline confounders (at least one for the intercept)
                  num_bin_L0 = 4,                    # number of  binary baseline confounders
                  num_cont_L0 = 4,     # num of  cont baseline confounders
                  # ----------Spline data constants for longitudinal variables--------
                  age_landmarks_per_subj = age_landmarks_per_subj_vec,  # num of rows of each individual's spline basis matrix (vector of size n)
                  pos = pos, # vector of starting position of each individual in B_i matrix
                  num_knots = num_eta_covariates
)


data <- list(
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

inits <- list(
  # outcome model parameters
  beta_Ti = matrix(0,
                   nrow = constants$N, ncol = constants$num_betaT),
  lambda_b = matrix(rgamma(constants$N*constants$B, constants$lambda_star, 1),
                    nrow = constants$N, ncol = constants$B),
  Theta_ib = matrix(0.1, nrow = constants$n, ncol = constants$B),
  exp_beta_X = rep(1, constants$n),
  
  
  # longitudinal mediator parameters M
  bi_M_sig_sq = rinvgamma(1, 1, 1),
  bi_M = rep(0,constants$n),
  theta_M_t = array(0,
                    c(constants$N, constants$M, constants$K)),
  eta_M_t = array(0,
                  c(constants$N, constants$M, constants$num_knots)),
  sigma_sq_M_t = array(rinvgamma(constants$N * constants$M , 1, 1),
                       c(constants$N, constants$M)),
  fixed_time_mu_M = rep(0, constants$n),
  
  
  # longitudinal confounder parameters
  bi_L_sig_sq = rinvgamma(1, 1, 1),
  bi_L = rep(0,constants$n),
  theta_L_t = array(0,
                    c(constants$N, constants$M, constants$K)),
  eta_L_t = array(0,
                  c(constants$N, constants$M, constants$num_knots)),
  fixed_time_mu_L = rep(0, constants$n),
  
  # treatment assignment parameters
  bi_Z_sig_sq = rinvgamma(1, 1, 1),
  bi_Z = rep(0,constants$n),
  theta_Z_t = array(0,
                    c(constants$N, constants$M, constants$K)),
  eta_Z_t = array(0,
                  c(constants$N, constants$M, constants$num_knots)),
  fixed_time_mu_Z = rep(0, constants$n),
  
  # baseline covariates model parameters
  
  mu_Cont_L0i = array(rnorm(constants$N * constants$M * constants$num_cont_L0,
                            0, 100),
                      c(constants$N, constants$M, constants$num_cont_L0)),
  sigma_sq_Cont_L0i = array(rinvgamma(constants$N * constants$M * constants$num_cont_L0,
                                      1, 1),
                            c(constants$N, constants$M, constants$num_cont_L0)),
  pr_Bin_L0i = array(0.5,
                     c(constants$N, constants$M, constants$num_bin_L0)),
  
  # Spline basis matrix for each subject (3D array: n x max_age_landmarks x num_knots)
  B_i = array(0, c(constants$n, max(constants$age_landmarks_per_subj), constants$num_knots)),
  # EDPM parameters
  # OPTIMIZATION 5: Smart initialization using k-means clustering
  comp_num_outer = {
    # Initialize based on survival outcomes and baseline covariates
    km_outer <- kmeans(cbind(survival_df_wide$T_i, L0_df_wide[,-1]),
                       centers = min(constants$N, constants$n),
                       nstart = 10)
    km_outer$cluster
  },
  comp_num_inner = sample(1:constants$M, size = constants$n,
                          replace = TRUE),
  breaks_r = rbeta(constants$N, 1, 1),
  breaks_sr = matrix(rbeta(constants$N*constants$M, 1, 1),
                     nrow = constants$N, ncol = constants$M),
  # Initial values for alpha_thet (concentration parameter for inner DP)
  # Initialize at 1 (mean of Gamma(1,1) prior)
  alpha_thet = rep(1, constants$N)
)


ContEDPLong_model <- nimbleModel(code, constants, data, inits)  # model creation


compile_ContEDPLong_model <- compileNimble(ContEDPLong_model,
                                           showCompilerOutput = TRUE)  # model compilation

# MCMC configuration
config_MCMC <- configureMCMC(ContEDPLong_model,
                             useConjugacy = TRUE,
                             enableWAIC = TRUE,
                             onlySlice = FALSE,  # Allow more efficient samplers
                             monitors = c("beta_Ti", "lambda_b",
                                          "bi_M_sig_sq", 
                                          "theta_M_t", "eta_M_t","sigma_sq_M_t",
                                          "bi_L_sig_sq",
                                          "theta_L_t","eta_L_t",
                                          "bi_Z_sig_sq",
                                          "theta_Z_t", "eta_Z_t",
                                          "mu_Cont_L0i","sigma_sq_Cont_L0i",
                                          "pr_Bin_L0i",
                                          "breaks_r", "breaks_sr",
                                          "ksi_r","ksi_sr", "alpha_thet",
                                          "logDens"),
                             monitors2 = c("ksi_r", "ksi_sr"))  # Thin monitoring of mixing weights



config_MCMC$removeSamplers('logDens')   ## remove sampler assigned to 'logDens'
config_MCMC$addSampler(target = 'logDens', type = 'sumLogPostDens')   ## add our custom sampler


# ============================================================================
# OPTIMIZATION 1: Block samplers for correlated parameters
# ============================================================================
# Sample spline coefficients (eta) jointly for each cluster
# This improves mixing when spline coefficients are correlated

for(i in 1:num_outer_cluster_N){
  for(j in 1:num_inner_cluster_M){
    # Block sample eta_M_t for cluster (i,j)
    config_MCMC$removeSamplers(paste0("eta_M_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"))
    config_MCMC$addSampler(target = paste0("eta_M_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"),
                           type = "RW_block",
                           control = list(adaptive = TRUE, adaptInterval = 100))
    
    # Block sample eta_L_t for cluster (i,j)
    config_MCMC$removeSamplers(paste0("eta_L_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"))
    config_MCMC$addSampler(target = paste0("eta_L_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"),
                           type = "RW_block",
                           control = list(adaptive = TRUE, adaptInterval = 100))
    
    # Block sample eta_Z_t for cluster (i,j)
    config_MCMC$removeSamplers(paste0("eta_Z_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"))
    config_MCMC$addSampler(target = paste0("eta_Z_t[", i, ", ", j, ", 1:", num_eta_covariates, "]"),
                           type = "RW_block",
                           control = list(adaptive = TRUE, adaptInterval = 100))
  }
}

# Block sample beta_Ti coefficients for each outer cluster
for(i in 1:num_outer_cluster_N){
  config_MCMC$removeSamplers(paste0("beta_Ti[", i, ", 1:", length(coxPH_coeff_Ti), "]"))
  config_MCMC$addSampler(target = paste0("beta_Ti[", i, ", 1:", length(coxPH_coeff_Ti), "]"),
                         type = "RW_block",
                         control = list(adaptive = TRUE, adaptInterval = 100))
}

# ============================================================================
# OPTIMIZATION 2: Slice samplers for variance parameters
# ============================================================================
# Variance parameters often have skewed posteriors
# Slice samplers are more robust than Random Walk MH and require no tuning

cat("Adding slice samplers for variance parameters...\n")

# Remove default samplers for random intercept variances
config_MCMC$removeSamplers(c("bi_M_sig_sq", "bi_L_sig_sq", "bi_Z_sig_sq"))

# Add slice samplers (automatically adapt without manual tuning)
config_MCMC$addSampler(target = "bi_M_sig_sq", type = "slice")
config_MCMC$addSampler(target = "bi_L_sig_sq", type = "slice")
config_MCMC$addSampler(target = "bi_Z_sig_sq", type = "slice")

# Also add slice samplers for cluster-specific variance parameters
for(i in 1:num_outer_cluster_N){
  for(j in 1:num_inner_cluster_M){
    # Mediator variance parameters
    config_MCMC$removeSamplers(paste0("sigma_sq_M_t[", i, ", ", j, "]"))
    config_MCMC$addSampler(target = paste0("sigma_sq_M_t[", i, ", ", j, "]"),
                           type = "slice")
    
    # Continuous baseline covariate variance parameters
    for(k in 1:num_Cont_L0){
      config_MCMC$removeSamplers(paste0("sigma_sq_Cont_L0i[", i, ", ", j, ", ", k, "]"))
      config_MCMC$addSampler(target = paste0("sigma_sq_Cont_L0i[", i, ", ", j, ", ", k, "]"),
                             type = "slice")
    }
  }
}

cat("Slice samplers added successfully.\n")













mcmc <- buildMCMC(config_MCMC)
cmcmc <- compileNimble(mcmc, project = ContEDPLong_model, showCompilerOutput = TRUE)

# ============================================================================
# OPTIMIZATION 3: Parallel chains for faster computation
# ============================================================================
num_iter = 20000;  num_burnin = 17500; num_chains= 4; num_thin = 10

# Option A: Parallel chains (RECOMMENDED if you have 4+ cores)
library(parallel)

# Detect available cores (respects SLURM allocation if present)
slurm_cpus <- Sys.getenv("SLURM_CPUS_PER_TASK")
if (slurm_cpus != "") {
  num_cores <- as.integer(slurm_cpus)
  cat("Running on SLURM cluster with", num_cores, "allocated CPUs\n")
} else {
  num_cores <- min(num_chains, detectCores() - 1)  # Leave 1 core free for local runs
  cat("Running locally with", num_cores, "CPUs\n")
}

cl <- makeCluster(num_cores)

samples_allChains <- runMCMC(cmcmc, niter = num_iter, nburnin = num_burnin, nchains = num_chains,
                             setSeed = TRUE, thin = num_thin, WAIC = TRUE,
                             samplesAsCodaMCMC = TRUE)

stopCluster(cl)

# Option B: Sequential (if parallelization causes issues)
# samples_allChains <- runMCMC(cmcmc, niter = num_iter, nburnin = num_burnin, nchains = num_chains,
#                              setSeed = TRUE, thin = num_thin, WAIC = TRUE)

posterior_samples <- samples_allChains$samples   # list of nchains matrices

summary(samples_allChains)

samples_allChains$WAIC



saveRDS(posterior_samples, file = "posterior_samples_EDPM_HypAtBasePopn_N10M4.RDS")










##################################################################################
########################### Trace plots ##########################################

# Combine matrices into a long-format dataframe
n_rows = (num_iter - num_burnin)/num_thin
posterior_samples_long <- bind_rows(
  lapply(names(posterior_samples), function(chain_name) {
    as.data.frame(posterior_samples[[chain_name]]) %>%
      mutate(Iteration = 1:n_rows, Chain = chain_name)
  }),
  .id = "ChainID"
)





### Plot model sum-posterior-log-density


# Filter only columns of interest
columns_of_interest <- paste0("logDens")
posterior_samples_long_filtered <- posterior_samples_long %>%
  select(Iteration, Chain, all_of(columns_of_interest)) %>%
  pivot_longer(cols = starts_with("logDens"), names_to = "Parameter", values_to = "Value")


traceplot_post_log_density <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
  geom_line() +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
  scale_color_manual(values = c("chain1" = "blue", "chain2" = "red", 
                                "chain3" = "green", "chain4" = "purple")) +
  theme_minimal() +
  labs(
    title = "Traceplots for sum-posterior-log-density",
    color = "Chain",
    x = "Iteration",
    y = "Value"
  ) +
  theme(
    strip.text = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )




# Save the traceplot
ggsave("traceplot_post_log_density.png")











### Plot ksi_r




# Filter only columns of interest
columns_of_interest <- paste0("ksi_r[", 1:num_outer_cluster_N, "]")
posterior_samples_long_filtered <- posterior_samples_long %>%
  select(Iteration, Chain, all_of(columns_of_interest)) %>%
  pivot_longer(cols = starts_with("ksi_r"), names_to = "Parameter", values_to = "Value")

# Plot traceplots for 10 parameters
traceplot_ksi_r <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
  geom_line() +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
  scale_color_manual(values = c("chain1" = "blue", "chain2" = "red", 
                                "chain3" = "green", "chain4" = "purple")) +
  theme_minimal() +
  labs(
    title = "Traceplots for ksi_r",
    color = "Chain",
    x = "Iteration",
    y = "Value"
  ) +
  theme(
    strip.text = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12)
  )

# Save the traceplot as PDF
ggsave("traceplot_ksi_r.pdf", plot = traceplot_ksi_r, width = 11, height = 8.5)







### Plot ksi_sr (all outer clusters in single PDF)

cat("Creating comprehensive PDF for ksi_sr...\n")
pdf("traceplot_ksi_sr_ALL.pdf", width = 11, height = 8.5)

for(i in 1:num_outer_cluster_N){
  # Filter only columns of interest
  columns_of_interest <- paste0("ksi_sr[",i,", ",1:num_inner_cluster_M,"]")
  posterior_samples_long_filtered <- posterior_samples_long %>%
    select(Iteration, Chain, all_of(columns_of_interest)) %>%
    pivot_longer(cols = starts_with("ksi_sr"), names_to = "Parameter", values_to = "Value")
  
  # Plot traceplots for this outer cluster
  traceplot_ksi_sr <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
    geom_line() +
    facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
    scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                  "chain3" = "green", "chain4" = "purple")) +
    theme_minimal() +
    labs(
      title = paste0("Traceplots for ksi_sr - Outer Cluster ", i),
      subtitle = paste0("Inner clusters: 1 to ", num_inner_cluster_M),
      color = "Chain",
      x = "Iteration",
      y = "Value"
    ) +
    theme(
      strip.text = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, face = "bold")
    )
  
  print(traceplot_ksi_sr)  # Print to PDF
}

dev.off()  # Close PDF
cat(" Saved: traceplot_ksi_sr_ALL.pdf\n")








### Plot beta_Ti (all outer clusters in single PDF)

cat("Creating comprehensive PDF for beta_Ti...\n")
pdf("traceplot_beta_Ti_ALL.pdf", width = 11, height = 8.5)

num_betaT = length(coxPH_coeff_Ti)
for(i in 1:num_outer_cluster_N){
  # Filter only columns of interest
  columns_of_interest <- paste0("beta_Ti[",i,", ",1:num_betaT,"]")
  posterior_samples_long_filtered <- posterior_samples_long %>%
    select(Iteration, Chain, all_of(columns_of_interest)) %>%
    pivot_longer(cols = starts_with("beta_Ti"), names_to = "Parameter", values_to = "Value")
  
  # Plot traceplots for this outer cluster
  traceplot_beta_Ti <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
    geom_line() +
    facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
    scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                  "chain3" = "green", "chain4" = "purple")) +
    theme_minimal() +
    labs(
      title = paste0("Traceplots for beta_Ti - Outer Cluster ", i),
      subtitle = paste0("Cox PH coefficients (", num_betaT, " parameters)"),
      color = "Chain",
      x = "Iteration",
      y = "Value"
    ) +
    theme(
      strip.text = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, face = "bold")
    )
  
  print(traceplot_beta_Ti)  # Print to PDF
}

dev.off()  # Close PDF
cat("Saved: traceplot_beta_Ti_ALL.pdf\n")




### Plot lambda_b (all outer clusters in single PDF)

cat("Creating comprehensive PDF for lambda_b...\n")
pdf("traceplot_lambda_b_ALL.pdf", width = 11, height = 8.5)

for(i in 1:num_outer_cluster_N){
  # Filter only columns of interest
  columns_of_interest <- paste0("lambda_b[",i,", ",1:B,"]")
  posterior_samples_long_filtered <- posterior_samples_long %>%
    select(Iteration, Chain, all_of(columns_of_interest)) %>%
    pivot_longer(cols = starts_with("lambda_b"), names_to = "Parameter", values_to = "Value")
  
  # Plot traceplots for this outer cluster
  traceplot_lambda_b <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
    geom_line() +
    facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
    scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                  "chain3" = "green", "chain4" = "purple")) +
    theme_minimal() +
    labs(
      title = paste0("Traceplots for lambda_b - Outer Cluster ", i),
      subtitle = paste0("Baseline hazard parameters (", B, " intervals)"),
      color = "Chain",
      x = "Iteration",
      y = "Value"
    ) +
    theme(
      strip.text = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, face = "bold")
    )
  
  print(traceplot_lambda_b)  # Print to PDF
}

dev.off()  # Close PDF
cat("Saved: traceplot_lambda_b_ALL.pdf\n")










### Plot sigma_sq_M_t (all outer clusters in single PDF)

cat("Creating comprehensive PDF for sigma_sq_M_t...\n")
pdf("traceplot_sigma_sq_M_t_ALL.pdf", width = 11, height = 8.5)

for(i in 1:num_outer_cluster_N){
  # Filter only columns of interest
  columns_of_interest <- paste0("sigma_sq_M_t[",i,", ",1:num_inner_cluster_M,"]")
  posterior_samples_long_filtered <- posterior_samples_long %>%
    select(Iteration, Chain, all_of(columns_of_interest)) %>%
    pivot_longer(cols = starts_with("sigma_sq_M_t"), names_to = "Parameter", values_to = "Value")
  
  # Plot traceplots for this outer cluster
  traceplot_sigma_sq_M_t <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
    geom_line() +
    facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
    scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                  "chain3" = "green", "chain4" = "purple")) +
    theme_minimal() +
    labs(
      title = paste0("Traceplots for sigma_sq_M_t - Outer Cluster ", i),
      subtitle = paste0("Mediator variance parameters - Inner clusters: 1 to ", num_inner_cluster_M),
      color = "Chain",
      x = "Iteration",
      y = "Value"
    ) +
    theme(
      strip.text = element_text(size = 10),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, face = "bold")
    )
  
  print(traceplot_sigma_sq_M_t)  # Print to PDF
}

dev.off()  # Close PDF
cat("Saved: traceplot_sigma_sq_M_t_ALL.pdf\n")




### Plot alpha_thet (concentration parameters for inner DP)

cat("Creating PDF for alpha_thet...\n")

# Filter only columns of interest
columns_of_interest <- paste0("alpha_thet[", 1:num_outer_cluster_N, "]")
posterior_samples_long_filtered <- posterior_samples_long %>%
  select(Iteration, Chain, all_of(columns_of_interest)) %>%
  pivot_longer(cols = starts_with("alpha_thet"), names_to = "Parameter", values_to = "Value")

# Create traceplot
traceplot_alpha_thet <- ggplot(posterior_samples_long_filtered, aes(x = Iteration, y = Value, color = Chain)) +
  geom_line() +
  facet_wrap(~ Parameter, scales = "free_y", ncol = 2) +  # Organize plots in a grid
  scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                "chain3" = "green", "chain4" = "purple")) +
  theme_minimal() +
  labs(
    title = "Traceplots for alpha_thet (DP Concentration Parameters)",
    subtitle = paste0("Inner level concentration parameters - ", num_outer_cluster_N, " outer clusters"),
    color = "Chain",
    x = "Iteration",
    y = "Value"
  ) +
  theme(
    strip.text = element_text(size = 10),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    plot.title = element_text(size = 14, face = "bold")
  )

# Save as PDF
ggsave("traceplot_alpha_thet.pdf", plot = traceplot_alpha_thet, width = 11, height = 8.5)
cat("Saved: traceplot_alpha_thet.pdf\n")




##################################################################################
### COMPREHENSIVE TRACEPLOTS FOR THETA AND ETA PARAMETERS (MULTI-PAGE PDFs) #####
##################################################################################

cat("\n========================================\n")
cat("Generating comprehensive PDF traceplots...\n")
cat("========================================\n")

# Function to create multi-page PDF traceplots
create_multipage_traceplot_pdf <- function(param_name, num_outer, num_inner, num_covariates,
                                           posterior_data, pdf_filename) {
  
  cat(paste0("Creating traceplots for ", param_name, "...\n"))
  
  # Open PDF device with multiple pages
  pdf(pdf_filename, width = 11, height = 8.5)  # Letter size landscape
  
  # Loop through all outer and inner clusters
  for(i in 1:num_outer) {
    for(j in 1:num_inner) {
      # Build parameter names for this cluster
      param_cols <- paste0(param_name, "[", i, ", ", j, ", ", 1:num_covariates, "]")
      
      # Filter data for these parameters
      traceplot_data <- posterior_data %>%
        select(Iteration, Chain, all_of(param_cols)) %>%
        pivot_longer(cols = starts_with(param_name),
                     names_to = "Parameter",
                     values_to = "Value")
      
      # Create traceplot with grid layout
      p <- ggplot(traceplot_data, aes(x = Iteration, y = Value, color = Chain)) +
        geom_line(linewidth = 0.5) +
        facet_wrap(~ Parameter, scales = "free_y", ncol = 3) +
        scale_color_manual(values = c("chain1" = "blue", "chain2" = "red",
                                      "chain3" = "green", "chain4" = "purple")) +
        theme_minimal() +
        labs(
          title = paste0("Traceplots for ", param_name, " [Outer Cluster ", i,
                         ", Inner Cluster ", j, "]"),
          subtitle = paste0("N=", num_outer, ", M=", num_inner,
                            " | Covariates: ", num_covariates),
          color = "Chain",
          x = "Iteration",
          y = "Value"
        ) +
        theme(
          plot.title = element_text(size = 14, face = "bold"),
          plot.subtitle = element_text(size = 10),
          strip.text = element_text(size = 8),
          axis.title = element_text(size = 10),
          legend.position = "bottom"
        )
      
      print(p)  # Print to PDF
    }
  }
  
  dev.off()  # Close PDF
  cat(paste0(" Saved: ", pdf_filename, "\n"))
}


# Extract dimensions
K <- ncol(L0_df_long)  # Number of baseline covariates
num_knots <- num_eta_covariates  # Number of spline knots

cat(paste0("\nModel dimensions:\n"))
cat(paste0("  - Outer clusters (N): ", num_outer_cluster_N, "\n"))
cat(paste0("  - Inner clusters (M): ", num_inner_cluster_M, "\n"))
cat(paste0("  - Baseline covariates (K): ", K, "\n"))
cat(paste0("  - Spline knots: ", num_knots, "\n\n"))


# Generate PDF traceplots for theta parameters
cat("1/6: theta_Z_t (exposure coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "theta_Z_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = K,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_theta_Z_t_ALL.pdf"
)

cat("2/6: theta_L_t (confounder coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "theta_L_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = K,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_theta_L_t_ALL.pdf"
)

cat("3/6: theta_M_t (mediator coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "theta_M_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = K,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_theta_M_t_ALL.pdf"
)

# Generate PDF traceplots for eta (spline) parameters
cat("4/6: eta_Z_t (exposure spline coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "eta_Z_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = num_knots,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_eta_Z_t_ALL.pdf"
)

cat("5/6: eta_L_t (confounder spline coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "eta_L_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = num_knots,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_eta_L_t_ALL.pdf"
)

cat("6/6: eta_M_t (mediator spline coefficients)...\n")
create_multipage_traceplot_pdf(
  param_name = "eta_M_t",
  num_outer = num_outer_cluster_N,
  num_inner = num_inner_cluster_M,
  num_covariates = num_knots,
  posterior_data = posterior_samples_long,
  pdf_filename = "traceplots_eta_M_t_ALL.pdf"
)

cat("\n========================================\n")
cat("All PDF traceplots generated successfully!\n")
cat("========================================\n")
cat("\nGenerated files:\n")
cat("  1. traceplots_theta_Z_t_ALL.pdf\n")
cat("  2. traceplots_theta_L_t_ALL.pdf\n")
cat("  3. traceplots_theta_M_t_ALL.pdf\n")
cat("  4. traceplots_eta_Z_t_ALL.pdf\n")
cat("  5. traceplots_eta_L_t_ALL.pdf\n")
cat("  6. traceplots_eta_M_t_ALL.pdf\n")
cat("\nEach PDF contains traceplots for all N×M cluster combinations.\n")
cat("========================================\n\n")

