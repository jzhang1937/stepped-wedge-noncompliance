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

# process data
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

### cluster average ###
source("estimators.R")
source("estimator_helpers.R")

alpha = 0.05

# ITT
data_ITT <- data
data_ITT$D <- NULL

cluster_average_ANCOVAI.ITT <- cluster_average_ANCOVAI(data = data_ITT)
cluster_average_ANCOVAIII.ITT <- cluster_average_ANCOVAIII(data = data_ITT)
cluster_average_unANCOVA.ITT <- cluster_average_unadjusted_ANCOVA(data = data_ITT)

# ANCOVA point estimates
cluster_average_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAI, 
                                                 tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_average_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_ANCOVAIII,
                                                   tol = 0.01, max_iter = 20, min = -1, max = 1)
unANCOVA.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_average_unadjusted_ANCOVA, 
                                                  tol = 0.01, max_iter = 20, min = -1, max = 1)
cluster_average_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.214)
cluster_average_ANCOVAI.point.est.confirm$CR3_deviate
cluster_average_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -0.160)
cluster_average_ANCOVAIII.point.est.confirm$CR3_deviate
unANCOVA.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_average_unadjusted_ANCOVA, lambda = -0.142)
unANCOVA.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_average_ANCOVAI
# 90%
cluster_average_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.033)
cluster_average_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.657)
cluster_average_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_average_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = 0.087)
cluster_average_ANCOVAI.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAI.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAI, lambda = -0.868)
cluster_average_ANCOVAI.lower.ci.CR3.95$CR3_deviate

# cluster_average_ANCOVAIII
# 90%
cluster_average_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.232)
cluster_average_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -0.811)
cluster_average_ANCOVAIII.lower.ci.CR3.90$CR3_deviate

# 95%
cluster_average_ANCOVAIII.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = 0.322)
cluster_average_ANCOVAIII.upper.ci.CR3.95$CR3_deviate
cluster_average_ANCOVAIII.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_ANCOVAIII, lambda = -1.103)
cluster_average_ANCOVAIII.lower.ci.CR3.95$CR3_deviate

# unadjusted ANCOVA
# 90%
unANCOVA.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_unadjusted_ANCOVA, lambda = 0.038)
unANCOVA.upper.ci.CR3.90$CR3_deviate
unANCOVA.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_average_unadjusted_ANCOVA, lambda = -0.344)
unANCOVA.lower.ci.CR3.90$CR3_deviate

# 95%
unANCOVA.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_unadjusted_ANCOVA, lambda = 0.119)
unANCOVA.upper.ci.CR3.95$CR3_deviate
unANCOVA.lower.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_average_unadjusted_ANCOVA, lambda = -0.485)
unANCOVA.lower.ci.CR3.95$CR3_deviate



### scaled cluster totals ###
cluster_scaled_ANCOVAI.ITT <- cluster_scaled_ANCOVAI(data = data_ITT)
cluster_scaled_ANCOVAIII.ITT <- cluster_scaled_ANCOVAIII(data = data_ITT)
cluster_scaled_unANCOVA.ITT <- cluster_scaled_unadjusted_ANCOVA(data = data_ITT)

# ANCOVA point estimates
cluster_scaled_ANCOVAI.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAI, 
                                                                 tol = 0.01, max_iter = 30, min = -10, max = 10)
cluster_scaled_ANCOVAIII.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_ANCOVAIII,
                                                                   tol = 0.01, max_iter = 30, min = -10, max = 10)
unANCOVA.point.est <- effect_ratio_point_estimate(data = data, test_function = cluster_scaled_unadjusted_ANCOVA, 
                                                  tol = 0.01, max_iter = 30, min = -10, max = 10)
cluster_scaled_ANCOVAI.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -6.82)
cluster_scaled_ANCOVAI.point.est.confirm$CR3_deviate
cluster_scaled_ANCOVAIII.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -6.27)
cluster_scaled_ANCOVAIII.point.est.confirm$CR3_deviate
unANCOVA.point.est.confirm <- effect_ratio_test(data = data, test_function = cluster_scaled_unadjusted_ANCOVA, lambda = -6.78)
unANCOVA.point.est.confirm$CR3_deviate

# ANCOVA CIs
threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# cluster_scaled_ANCOVAI
# 90%
cluster_scaled_ANCOVAI.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 2.642)
cluster_scaled_ANCOVAI.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAI.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = -4.179)
cluster_scaled_ANCOVAI.lower.ci.CR3.90$CR3_deviate
# 95%
cluster_scaled_ANCOVAI.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAI, lambda = 3.982)
cluster_scaled_ANCOVAI.upper.ci.CR3.95$CR3_deviate

# cluster_scaled_ANCOVAIII
# 90%
cluster_scaled_ANCOVAIII.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = 2.741)
cluster_scaled_ANCOVAIII.upper.ci.CR3.90$CR3_deviate
cluster_scaled_ANCOVAIII.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = -4.179)
cluster_scaled_ANCOVAIII.lower.ci.CR3.90$CR3_deviate

# 95%
cluster_scaled_ANCOVAIII.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_ANCOVAIII, lambda = 4.148)
cluster_scaled_ANCOVAIII.upper.ci.CR3.95$CR3_deviate

# unadjusted ANCOVA
# 90%
unANCOVA.upper.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_unadjusted_ANCOVA, lambda = 3.851)
unANCOVA.upper.ci.CR3.90$CR3_deviate
unANCOVA.lower.ci.CR3.90 <- effect_ratio_test(data = data, test_function = cluster_scaled_unadjusted_ANCOVA, lambda = -4.179)
unANCOVA.lower.ci.CR3.90$CR3_deviate

# 95%
unANCOVA.upper.ci.CR3.95 <- effect_ratio_test(data = data, test_function = cluster_scaled_unadjusted_ANCOVA, lambda = 4.179)
unANCOVA.upper.ci.CR3.95$CR3_deviate









