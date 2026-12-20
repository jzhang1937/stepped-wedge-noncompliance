library(dplyr)
library(tableone)
library(xtable)
library(ggplot2)
library(purrr)
library(tidyr)
library(broom)
library(sandwich)
library(lmtest)
library(tibble)
source("estimators.R")
source("estimator_helpers.R")

redat= read.csv('AnalysisFile.csv')

### mITT sample analysis
re_mitt=redat[redat$mITT==1,]


### ranking death at 99th percentile ~ 26 days
re_mitt$ranked_los= ifelse(re_mitt$new_death_dispo_add==1,quantile(re_mitt$outcome_los_hrs_add, probs = 0.99),re_mitt$outcome_los_hrs_add)
re_mitt$time= as.factor(re_mitt$step)
re_mitt$intervention=relevel(as.factor(re_mitt$intervention), ref='0')

# process data, length of stay
data <- re_mitt %>% mutate(time = as.numeric(time) - 1) %>%
  mutate(outcome = log(ranked_los)) %>%
  rename("treatment" = "intervention") %>% 
  rename("period" = "time") %>% 
  rename("cluster" = "id_site") %>% 
  rename("D" = "noted_consult") 

# Extract relevant covariates and the treatment.
# intervention is the treatment
relevant <- c("treatment","D","outcome","cluster","age","mari_cat","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu", "period")

clean_data <- cbind(data[,relevant])
clean_data <- na.omit(clean_data)
clean_data$treatment <- as.numeric(clean_data$treatment)

# add cluster-period size
clean_data <- clean_data %>% group_by(cluster, period) %>%
  mutate(cluster_period_size = n()) %>%
  ungroup()

covariates <- c("age","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu")

# Create one hot-encoded covariate matrix.
covariate_matrix <- clean_data[,covariates]
covariate_matrix$admi_cat <- as.factor(covariate_matrix$admi_cat)

# Convert factor variables to one-hot encoding
one_hot_covariate_matrix <- model.matrix(~ . - 1, data = covariate_matrix)
# get rid of redundant categorical column to prevent collinear
one_hot_covariate_matrix <- as.matrix(one_hot_covariate_matrix[,-which(colnames(one_hot_covariate_matrix) == "admi_cat1")])

# Get rid of period mean
df <- data.frame(cbind(one_hot_covariate_matrix, period = factor(clean_data$period)))
demean_one_hot_covariate_matrix <- df %>% mutate(period = factor(period)) %>%
  group_by(period) %>%
  mutate_at(vars(-period), funs(. - mean(.)))
demean_one_hot_covariate_matrix = as.matrix(demean_one_hot_covariate_matrix[,-which(colnames(demean_one_hot_covariate_matrix) == "period")])

# bind the one_hot with the outcome, treatment.
data <- data.frame(D = clean_data[,"D"], outcome = clean_data[,"outcome"] ,
                   treatment = clean_data[,"treatment"], period = clean_data[,"period"], cluster = clean_data[,"cluster"])
data$treatment <- data$treatment - 1
data <- bind_cols(data, demean_one_hot_covariate_matrix)

covariate_names = colnames(data)[6:ncol(data)]

source("estimators.R")
source("estimator_helpers.R")

# HT function factory
stepped_wedge_HT_function <- function(reg_adjust = TRUE, mixed_model = FALSE, full_data = FALSE) {
  if (reg_adjust & !full_data) {
    placeholder <- function(data) {
      return(stepped_wedge_HT(data = data, reg_adjust = TRUE, mixed_model = FALSE,
                              full_data = FALSE))
    }
  } else if(reg_adjust & full_data) {
    placeholder <- function(data) {
      return(stepped_wedge_HT(data = data, reg_adjust = TRUE, mixed_model = FALSE,
                              full_data = TRUE))
    }
  } else if(!reg_adjust & mixed_model) {
    placeholder <- function(data) {
      return(stepped_wedge_HT(data = data, reg_adjust = FALSE, mixed_model = TRUE,
                              full_data = FALSE))
    }
  } else if(!reg_adjust & !mixed_model) {
    placeholder <- function(data) {
      return(stepped_wedge_HT(data = data, reg_adjust = FALSE, mixed_model = FALSE,
                              full_data = FALSE))
    }
  }
  return(placeholder)
}
# adjust and no adjust functions
stepped_wedge_HT_no_adjust <- stepped_wedge_HT_function(reg_adjust = FALSE, mixed_model = FALSE)
stepped_wedge_HT_reg_adjust <- stepped_wedge_HT_function(reg_adjust = TRUE, mixed_model = FALSE)
stepped_wedge_HT_lmm_adjust <- stepped_wedge_HT_function(reg_adjust = FALSE, mixed_model = TRUE)
stepped_wedge_HT_reg_full_adjust <- stepped_wedge_HT_function(reg_adjust = TRUE, mixed_model = FALSE,
                                                              full_data = TRUE)

alpha = 0.05

# ITT
data_ITT <- data
data_ITT$D <- NULL
# First stage
data_first_stage <- data
data_first_stage$outcome <- data_first_stage$D
data_first_stage$D <- NULL

print_results <- function(object) {
  print(object$est)
  print(object$deviate)
  print(object$est - qnorm(alpha / 2) * object$sd_est)
  print(object$est + qnorm(alpha / 2) * object$sd_est)
}

print_cons_results <- function(object) {
  print(object$est)
  print(object$cons_deviate)
  print(object$est - qnorm(alpha / 2) * object$cons_sd_est)
  print(object$est + qnorm(alpha / 2) * object$cons_sd_est)
}

ht.ITT <- stepped_wedge_HT_reg_adjust(data = data_ITT)
print_results(ht.ITT)
print_cons_results(ht.ITT)

ht.first <- stepped_wedge_HT_reg_adjust(data = data_first_stage)
print_results(ht.first)
print_cons_results(ht.first)

# point estimates
ht.point.est <- effect_ratio_point_estimate(data = data, test_function = stepped_wedge_HT_reg_adjust, 
                                                                 tol = 0.01, max_iter = 20, min = -1, max = 1)

ht.point.est.confirm <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.131)
ht.point.est.confirm$deviate
ht.point.est.confirm$cons_deviate

# 90%
ht.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.008)
ht.upper.ci.CR3.90$deviate
ht.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.271)
ht.lower.ci.CR3.90$deviate
# 90% cons 
ht.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.069)
ht.upper.ci.CR3.90$cons_deviate
ht.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.339)
ht.lower.ci.CR3.90$cons_deviate
# 95%
ht.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.037)
ht.upper.ci.CR3.95$deviate
ht.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.300)
ht.lower.ci.CR3.95$deviate
# 95%
ht.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.113)
ht.upper.ci.CR3.95$cons_deviate
ht.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.386)
ht.lower.ci.CR3.95$cons_deviate

# process data, readmission count 
data <- re_mitt %>% mutate(time = as.numeric(time) - 1) %>%
  mutate(outcome = readmcount30) %>%
  rename("treatment" = "intervention") %>% 
  rename("period" = "time") %>% 
  rename("cluster" = "id_site") %>% 
  rename("D" = "noted_consult") 

# Extract relevant covariates and the treatment.
# intervention is the treatment
relevant <- c("treatment","D","outcome","cluster","age","mari_cat","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu", "period")

clean_data <- cbind(data[,relevant])
clean_data <- na.omit(clean_data)
clean_data$treatment <- as.numeric(clean_data$treatment)

# add cluster-period size
clean_data <- clean_data %>% group_by(cluster, period) %>%
  mutate(cluster_period_size = n()) %>%
  ungroup()

covariates <- c("age","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu")

# Create one hot-encoded covariate matrix.
covariate_matrix <- clean_data[,covariates]
covariate_matrix$admi_cat <- as.factor(covariate_matrix$admi_cat)

# Convert factor variables to one-hot encoding
one_hot_covariate_matrix <- model.matrix(~ . - 1, data = covariate_matrix)
# get rid of redundant categorical column to prevent collinear
one_hot_covariate_matrix <- as.matrix(one_hot_covariate_matrix[,-which(colnames(one_hot_covariate_matrix) == "admi_cat1")])

# Get rid of period mean
df <- data.frame(cbind(one_hot_covariate_matrix, period = factor(clean_data$period)))
demean_one_hot_covariate_matrix <- df %>% mutate(period = factor(period)) %>%
  group_by(period) %>%
  mutate_at(vars(-period), funs(. - mean(.)))
demean_one_hot_covariate_matrix = as.matrix(demean_one_hot_covariate_matrix[,-which(colnames(demean_one_hot_covariate_matrix) == "period")])

# bind the one_hot with the outcome, treatment.
data <- data.frame(D = clean_data[,"D"], outcome = clean_data[,"outcome"] ,
                   treatment = clean_data[,"treatment"], period = clean_data[,"period"], cluster = clean_data[,"cluster"])
data$treatment <- data$treatment - 1
data <- bind_cols(data, demean_one_hot_covariate_matrix)

covariate_names = colnames(data)[6:ncol(data)]

source("estimators.R")
source("estimator_helpers.R")

alpha = 0.05

# ITT
data_ITT <- data
data_ITT$D <- NULL

ht.ITT <- stepped_wedge_HT_reg_adjust(data = data_ITT)
print_results(ht.ITT)
print_cons_results(ht.ITT)

# point estimates
ht.point.est <- effect_ratio_point_estimate(data = data, test_function = stepped_wedge_HT_reg_adjust, 
                                            tol = 0.01, max_iter = 20, min = -1, max = 1)

ht.point.est.confirm <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.005)
ht.point.est.confirm$deviate
ht.point.est.confirm$cons_deviate

# 90%
ht.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.070)
ht.upper.ci.CR3.90$deviate
ht.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.050)
ht.lower.ci.CR3.90$deviate
# 90% cons 
ht.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.119)
ht.upper.ci.CR3.90$cons_deviate
ht.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.090)
ht.lower.ci.CR3.90$cons_deviate
# 95%
ht.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.085)
ht.upper.ci.CR3.95$deviate
ht.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.060)
ht.lower.ci.CR3.95$deviate
# 95%
ht.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = 0.147)
ht.upper.ci.CR3.95$cons_deviate
ht.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = stepped_wedge_HT_reg_adjust, lambda = -0.109)
ht.lower.ci.CR3.95$cons_deviate
