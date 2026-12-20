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

threshold <- qt(1 - alpha / 2, df = 11 - 2)
threshold_90 <- qt(1 - 0.1 / 2, df = 11 - 2)

# ITT
data_ITT <- data
data_ITT$D <- NULL

print_results <- function(object) {
  print(object$est)
  print(object$CR3_deviate)
  print(object$est - threshold_90 * object$CR3_sd_est)
  print(object$est + threshold_90 * object$CR3_sd_est)
  print(object$est - threshold * object$CR3_sd_est)
  print(object$est + threshold * object$CR3_sd_est)
}

# ITT
# individual
ANCOVAI.ITT <- ANCOVAI(data = data_ITT)
ANCOVAIII.ITT <- ANCOVAIII(data = data_ITT)
unANCOVA.ITT <- unadjusted_ANCOVA(data = data_ITT)
print_results(ANCOVAI.ITT)
print_results(ANCOVAIII.ITT)
print_results(unANCOVA.ITT)
# average 
cluster_average_ANCOVAI.ITT <- cluster_average_ANCOVAI(data = data_ITT)
cluster_average_ANCOVAIII.ITT <- cluster_average_ANCOVAIII(data = data_ITT)
cluster_average_unANCOVA.ITT <- cluster_average_unadjusted_ANCOVA(data = data_ITT)
print_results(cluster_average_ANCOVAI.ITT)
print_results(cluster_average_ANCOVAIII.ITT)
print_results(cluster_average_unANCOVA.ITT)
# scaled cluster total
cluster_scaled_ANCOVAI.ITT <- cluster_scaled_ANCOVAI(data = data_ITT)
cluster_scaled_ANCOVAIII.ITT <- cluster_scaled_ANCOVAIII(data = data_ITT)
cluster_scaled_unANCOVA.ITT <- cluster_scaled_unadjusted_ANCOVA(data = data_ITT)
print_results(cluster_scaled_ANCOVAI.ITT)
print_results(cluster_scaled_ANCOVAIII.ITT)
print_results(cluster_scaled_unANCOVA.ITT)

# First stage
data_first_stage <- data
data_first_stage$outcome <- data_first_stage$D
data_first_stage$D <- NULL
# individual
ANCOVAI.ITT <- ANCOVAI(data = data_first_stage)
ANCOVAIII.ITT <- ANCOVAIII(data = data_first_stage)
unANCOVA.ITT <- unadjusted_ANCOVA(data = data_first_stage)
print_results(ANCOVAI.ITT)
print_results(ANCOVAIII.ITT)
print_results(unANCOVA.ITT)
# average 
cluster_average_ANCOVAI.ITT <- cluster_average_ANCOVAI(data = data_first_stage)
cluster_average_ANCOVAIII.ITT <- cluster_average_ANCOVAIII(data = data_first_stage)
cluster_average_unANCOVA.ITT <- cluster_average_unadjusted_ANCOVA(data = data_first_stage)
print_results(cluster_average_ANCOVAI.ITT)
print_results(cluster_average_ANCOVAIII.ITT)
print_results(cluster_average_unANCOVA.ITT)
# scaled cluster total
cluster_scaled_ANCOVAI.ITT <- cluster_scaled_ANCOVAI(data = data_first_stage)
cluster_scaled_ANCOVAIII.ITT <- cluster_scaled_ANCOVAIII(data = data_first_stage)
cluster_scaled_unANCOVA.ITT <- cluster_scaled_unadjusted_ANCOVA(data = data_first_stage)
print_results(cluster_scaled_ANCOVAI.ITT)
print_results(cluster_scaled_ANCOVAIII.ITT)
print_results(cluster_scaled_unANCOVA.ITT)
