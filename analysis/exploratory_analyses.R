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

redat= read.csv('../AnalysisFile.csv')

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
# Extract smaller set of relevant covariates and the treatment based on PI input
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

# Make a histogram of cluster-period sizes in the rollout periods
cluster_period_counts <- rename(count(data |> filter(period != 0 & period != 11), period, cluster), `cluster-period size` = n)
time_period_plot <- ggplot(data = cluster_period_counts, aes(x = `cluster-period size`)) +
  geom_histogram(bins = 50)+theme_bw(base_size = 18)
print(time_period_plot)
ggsave("analysis/cluster_period_counts.pdf", plot = time_period_plot)

# Make a table 1 excluding pre and post rollout
dummy_data <- data.frame(D = clean_data[,"D"], outcome = clean_data[,"outcome"] ,
                         treatment = clean_data[,"treatment"], period = clean_data[,"period"], cluster = clean_data[,"cluster"])
dummy_data$treatment <- dummy_data$treatment - 1
data_table1 <- bind_cols(dummy_data, df[,1:10]) %>% filter(period != 0 & period != 11)

table <- CreateTableOne(vars = colnames(data_table1)[6:15], strata = "treatment", data = data_table1, 
                        includeNA = FALSE, addOverall = FALSE, test = FALSE)

# Print table
# Convert TableOne to a printable format
table_df <- print(table, showAllLevels = TRUE, format = "p", quote = FALSE, smd = TRUE,
                  noSpaces = TRUE, catDigits = 2, contDigits = 2)

# Convert to data frame for xtable
table_df <- as.data.frame(table_df)

# Convert to LaTeX using xtable
table_latex <- xtable(table_df)

# Print LaTeX output
print(table_latex, type = "latex", include.rownames = TRUE)

# additional exploratory analysis
# maximum of primary outcome - 7.849194
max(data_table1$outcome)
# minimum of primary outcome - 3.669951
min(data_table1$outcome)

# maximum of secondary outcome - 4
max(re_mitt$readmcount30)
# minimum of secondary outcome - 0
min(re_mitt$readmcount30)

# proportion treated (0.4311099) and control (0.5688901)
# in rollout period (total 18515)
mean(data_table1$treatment)
1 - mean(data_table1$treatment)

### HEURISTIC CHECK of TREATMENT DURATION IRRELEVANCE ###
# Use raw covariates
data_raw <- data.frame(D = clean_data[,"D"], outcome = clean_data[,"outcome"] ,
                       treatment = clean_data[,"treatment"], period = clean_data[,"period"], cluster = clean_data[,"cluster"])
data_raw$treatment <- data_raw$treatment - 1
data_raw <- bind_cols(data_raw, one_hot_covariate_matrix)
# treated
treated_rollout <- data_raw |> filter(period != 0 & period != 11 & treatment == 1) |>
  group_by(cluster) %>%
  mutate(adopt = min(period),
         time_on_treatment = period - adopt) %>%
  ungroup()

# List of outcomes to test
outcomes <- c("D", "outcome")
treated_outcome_results <- map_dfr(outcomes, function(.outcome) {
  
  # Define model formula
  formula <- as.formula(paste(.outcome, "~ time_on_treatment + as.factor(period) + age + admi_cat2 +
                               admi_cat31 + admi_cat32 + elixscore_ahrq + sample_dem +
                               sample_esrd + sample_copd + mITT_TimeSince1st + enrolled_icu"))
  
  # Fit model
  model <- if (.outcome == "D") {
    glm(formula, data = treated_rollout, family = binomial)
  } else {
    lm(formula, data = treated_rollout)
  }
  
  # Cluster-robust SEs
  robust_vcov <- clubSandwich::vcovCR(model, cluster = treated_rollout$cluster, type = "CR3")
  robust_model <- clubSandwich::coef_test(model, vcov = robust_vcov)
  
  # Just filter directly — no need for broom::tidy()
  robust_model %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("time_on_treatment", term)) %>%
    mutate(outcome = .outcome)
})
saveRDS(treated_outcome_results, "treated_test_with_period.rds")

treated_outcome_factor_time_on_results <- map_dfr(outcomes, function(.outcome) {
  
  # Define model formula
  formula <- as.formula(paste(.outcome, "~ as.factor(time_on_treatment) + as.factor(period) + age + admi_cat2 +
                               admi_cat31 + admi_cat32 + elixscore_ahrq + sample_dem +
                               sample_esrd + sample_copd + mITT_TimeSince1st + enrolled_icu"))
  
  # Fit model
  model <- if (.outcome == "D") {
    glm(formula, data = treated_rollout, family = binomial)
  } else {
    lm(formula, data = treated_rollout)
  }
  
  # Cluster-robust SEs
  robust_vcov <- clubSandwich::vcovCR(model, cluster = treated_rollout$cluster, type = "CR2")
  robust_model <- clubSandwich::coef_test(model, vcov = robust_vcov)
  
  # Just filter directly — no need for broom::tidy()
  robust_model %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("time_on_treatment", term)) %>%
    mutate(outcome = .outcome)
})
saveRDS(treated_outcome_factor_time_on_results, "treated_test_factor_time_on_with_period.rds")

# control 
control_rollout <- data_raw |> filter(period != 0 & period != 11 & treatment == 0) |>
  group_by(cluster) %>%
  mutate(time_on_control = period) %>%
  ungroup()

control_outcome_results <- map_dfr(outcomes, function(.outcome) {
  
  # Define model formula
  formula <- as.formula(paste(.outcome, "~ time_on_control + age + admi_cat2 +
                               admi_cat31 + admi_cat32 + elixscore_ahrq + sample_dem +
                               sample_esrd + sample_copd + mITT_TimeSince1st + enrolled_icu"))
  
  # Fit model
  model <- if (.outcome == "D") {
    glm(formula, data = control_rollout, family = binomial)
  } else {
    lm(formula, data = control_rollout)
  }
  
  # Cluster-robust SEs
  robust_vcov <- clubSandwich::vcovCR(model, cluster = control_rollout$cluster, type = "CR3")
  robust_model <- clubSandwich::coef_test(model, vcov = robust_vcov)
  
  # Just filter directly — no need for broom::tidy()
  robust_model %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("time_on_control", term)) %>%
    mutate(outcome = .outcome)
})
saveRDS(control_outcome_results, "control_test_with_period.rds")

control_outcome_factor_time_on_results <- map_dfr(outcomes, function(.outcome) {
  
  # Define model formula
  formula <- as.formula(paste(.outcome, "~ as.factor(time_on_control) + age + admi_cat2 +
                               admi_cat31 + admi_cat32 + elixscore_ahrq + sample_dem +
                               sample_esrd + sample_copd + mITT_TimeSince1st + enrolled_icu"))
  
  # Fit model
  model <- if (.outcome == "D") {
    glm(formula, data = control_rollout, family = binomial)
  } else {
    lm(formula, data = control_rollout)
  }
  
  # Cluster-robust SEs
  robust_vcov <- clubSandwich::vcovCR(model, cluster = control_rollout$cluster, type = "CR2")
  robust_model <- clubSandwich::coef_test(model, vcov = robust_vcov)
  
  # Just filter directly — no need for broom::tidy()
  robust_model %>%
    as.data.frame() %>%
    tibble::rownames_to_column("term") %>%
    filter(grepl("time_on_control", term)) %>%
    mutate(outcome = .outcome)
})
saveRDS(control_outcome_factor_time_on_results, "control_test_factor_time_on_with_period.rds")
