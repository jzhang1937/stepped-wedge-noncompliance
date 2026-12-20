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

covariates <- c("age","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu", "cluster_period_size")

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

### cluster average, cluster-period size ###
source("estimators.R")
source("estimator_helpers.R")

alpha = 0.05

# ITT
data_ITT <- data
data_ITT$D <- NULL

cluster_average_ANCOVAI.ITT <- cluster_average_ANCOVAI(data = data_ITT)
cluster_average_ANCOVAIII.ITT <- cluster_average_ANCOVAIII(data = data_ITT)

# ANCOVA point estimates
cluster_average_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAI, 
                                                                 tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_average_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAIII,
                                                                   tol = 0.01, max_iter = 20, min = -1, max = 1)

cluster_average_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.215)
cluster_average_ANCOVAI.point.est.confirm$CR3_deviate
cluster_average_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -0.167)
cluster_average_ANCOVAIII.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_average_ANCOVAI
# 90%
cluster_average_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.070)
cluster_average_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.715)
cluster_average_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_average_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.138)
cluster_average_ANCOVAI.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.970)
cluster_average_ANCOVAI.lower.ci.CR3.95$CR3_deviate

# cluster_average_ANCOVAIII
# 90%
cluster_average_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.478)
cluster_average_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -1.29)
cluster_average_ANCOVAIII.lower.ci.CR3.90$CR3_deviate

# 95%
cluster_average_ANCOVAIII.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.614)
cluster_average_ANCOVAIII.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -1.595)
cluster_average_ANCOVAIII.lower.ci.CR3.95$CR3_deviate

### scaled cluster totals, cluster-period size ###
cluster_scaled_ANCOVAI.ITT <- cluster_scaled_ANCOVAI(data = data_ITT)
cluster_scaled_ANCOVAIII.ITT <- cluster_scaled_ANCOVAIII(data = data_ITT)
cluster_scaled_unANCOVA.ITT <- cluster_scaled_unadjusted_ANCOVA(data = data_ITT)

# ANCOVA point estimates
cluster_scaled_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAI, 
                                                                tol = 0.01, max_iter = 30, min = -10, max = 10)
cluster_scaled_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAIII,
                                                                  tol = 0.01, max_iter = 30, min = -10, max = 10)
cluster_scaled_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -1.376)
cluster_scaled_ANCOVAI.point.est.confirm$CR3_deviate
cluster_scaled_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -2.314)
cluster_scaled_ANCOVAIII.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_scaled_ANCOVAI
# 90%
cluster_scaled_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 1.141)
cluster_scaled_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -4.179)
cluster_scaled_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_scaled_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 1.622)
cluster_scaled_ANCOVAI.upper.ci.CR3.95$CR3_deviate
cluster_scaled_ANCOVAI.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -4.179)
cluster_scaled_ANCOVAI.lower.ci.CR3.95$CR3_deviate

# cluster_scaled_ANCOVAIII
# 90%
cluster_scaled_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = 4.179)
cluster_scaled_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -4.179)
cluster_scaled_ANCOVAIII.lower.ci.CR3.90$CR3_deviate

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

covariates <- c("age","admi_cat","elixscore_ahrq","sample_dem","sample_esrd","sample_copd","mITT_TimeSince1st","enrolled_icu","cluster_period_size")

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

### cluster average, cluster-period size ###
source("estimators.R")
source("estimator_helpers.R")

alpha = 0.05

# ITT
data_ITT <- data
data_ITT$D <- NULL

cluster_average_ANCOVAI.ITT <- cluster_average_ANCOVAI(data = data_ITT)
cluster_average_ANCOVAIII.ITT <- cluster_average_ANCOVAIII(data = data_ITT)

# ANCOVA point estimates
cluster_average_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAI, 
                                                                 tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_average_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAIII,
                                                                   tol = 0.01, max_iter = 20, min = -1, max = 1)

cluster_average_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.066)
cluster_average_ANCOVAI.point.est.confirm$CR3_deviate
cluster_average_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.069)
cluster_average_ANCOVAIII.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_average_ANCOVAI
# 90%
cluster_average_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.158)
cluster_average_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.015)
cluster_average_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_average_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.194)
cluster_average_ANCOVAI.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.042)
cluster_average_ANCOVAI.lower.ci.CR3.95$CR3_deviate

# cluster_average_ANCOVAIII
# 90%
cluster_average_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.294)
cluster_average_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -0.108)
cluster_average_ANCOVAIII.lower.ci.CR3.90$CR3_deviate

# 95%
cluster_average_ANCOVAIII.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.395)
cluster_average_ANCOVAIII.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -0.151)
cluster_average_ANCOVAIII.lower.ci.CR3.95$CR3_deviate

### scaled cluster totals, cluster-period size ###
cluster_scaled_ANCOVAI.ITT <- cluster_scaled_ANCOVAI(data = data_ITT)
cluster_scaled_ANCOVAIII.ITT <- cluster_scaled_ANCOVAIII(data = data_ITT)
cluster_scaled_unANCOVA.ITT <- cluster_scaled_unadjusted_ANCOVA(data = data_ITT)

# ANCOVA point estimates
cluster_scaled_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAI, 
                                                                tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_scaled_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAIII,
                                                                  tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_scaled_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 0.006)
cluster_scaled_ANCOVAI.point.est.confirm$CR3_deviate
cluster_scaled_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -0.03)
cluster_scaled_ANCOVAIII.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_scaled_ANCOVAI
# 90%
cluster_scaled_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 0.111)
cluster_scaled_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -0.141)
cluster_scaled_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_scaled_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 0.133)
cluster_scaled_ANCOVAI.upper.ci.CR3.95$CR3_deviate
cluster_scaled_ANCOVAI.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -0.190)
cluster_scaled_ANCOVAI.lower.ci.CR3.95$CR3_deviate

# cluster_scaled_ANCOVAIII
# 90%
cluster_scaled_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = 4)
cluster_scaled_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -4)
cluster_scaled_ANCOVAIII.lower.ci.CR3.90$CR3_deviate
