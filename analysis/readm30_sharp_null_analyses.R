library(dplyr)
library(tableone)
library(xtable)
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

# bind the one_hot with the outcome, treatment
data <- data.frame(D = clean_data[,"D"], outcome = clean_data[,"outcome"] ,
                   treatment = clean_data[,"treatment"], period = clean_data[,"period"], cluster = clean_data[,"cluster"])
data$treatment <- data$treatment - 1
data <- bind_cols(data, demean_one_hot_covariate_matrix)

covariate_names = colnames(data)[6:ncol(data)]

source("estimators.R")
source("estimator_helpers.R")
source("sharp_null.R")
# ANCOVAI and ANCOVA III and unadjusted
alpha = 0.05
M = 5000

# ITT
data_ITT <- data
data_ITT$D <- NULL

# ANCOVA
sharp_null_unadjANC <- readRDS("readm30_sharp_null_unadjANC.rds")
sharp_null_unadjANC <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = unadjusted_ANCOVA_DB)
pval <- (1 + sum(abs(sapply(sharp_null_unadjANC$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_unadjANC$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_unadjANC$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_unadjANC$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_unadjANC, "readm30_sharp_null_unadjANC.rds")

sharp_null_ANCI <- readRDS("readm30_sharp_null_ANCI.rds")
sharp_null_ANCI <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = ANCOVAI_DB)
pval <- (1 + sum(abs(sapply(sharp_null_ANCI$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_ANCI$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_ANCI$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_ANCI$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_ANCI, "readm30_sharp_null_ANCI.rds")

sharp_null_ANCIII <- readRDS("readm30_sharp_null_ANCIII.rds")
sharp_null_ANCIII <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = ANCOVAIII_DB)
pval <- (1 + sum(abs(sapply(sharp_null_ANCIII$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_ANCIII$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_ANCIII$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_ANCIII$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_ANCIII, "readm30_sharp_null_ANCIII.rds")

# avg ANCOVA
sharp_null_unadjavgANC <- readRDS("readm30_sharp_null_unadj_avgANC.rds")
sharp_null_unadjavgANC <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_average_unadjusted_ANCOVA)
pval <- (1 + sum(abs(sapply(sharp_null_unadjavgANC$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_unadjavgANC$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_unadjavgANC$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_unadjavgANC$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_unadjavgANC, "readm30_sharp_null_unadj_avgANC.rds")


sharp_null_avgANCI <- readRDS("readm30_sharp_null_avgANCI.rds")
sharp_null_avgANCI <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_average_ANCOVAI)
pval <- (1 + sum(abs(sapply(sharp_null_avgANCI$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_avgANCI$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_avgANCI$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_avgANCI$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_avgANCI, "readm30_sharp_null_avgANCI.rds")

sharp_null_avgANCIII <- readRDS("readm30_sharp_null_avgANCIII.rds")
sharp_null_avgANCIII <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_average_ANCOVAIII)
pval <- (1 + sum(abs(sapply(sharp_null_avgANCIII$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_avgANCIII$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_avgANCIII$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_avgANCIII$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_avgANCIII, "readm30_sharp_null_avgANCIII.rds")

# scaled ANCOVA
sharp_null_unadjscaledANC <- readRDS("readm30_sharp_null_unadj_scaledANC.rds")
sharp_null_unadjscaledANC <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_scaled_unadjusted_ANCOVA)
pval <- (1 + sum(abs(sapply(sharp_null_unadjscaledANC$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_unadjscaledANC$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_unadjscaledANC$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_unadjscaledANC$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_unadjscaledANC, "readm_30sharp_null_unadj_scaledANC.rds")


sharp_null_scaledANCI <- readRDS("readm30_sharp_null_scaledANCI.rds")
sharp_null_scaledANCI <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_scaled_ANCOVAI)
pval <- (1 + sum(abs(sapply(sharp_null_scaledANCI$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_scaledANCI$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_scaledANCI$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_scaledANCI$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_scaledANCI, "readm30_sharp_null_scaledANCI.rds")

sharp_null_scaledANCIII <- readRDS("readm30_sharp_null_scaledANCIII.rds")
sharp_null_scaledANCIII <- stepped_wedge_FRT(data = data_ITT, M = M, test_statistic = cluster_scaled_ANCOVAIII)
pval <- (1 + sum(abs(sapply(sharp_null_scaledANCIII$permT, function(x) sum(x[["DB_deviate"]]))) >= 
                   abs(sum(sharp_null_scaledANCIII$obsT$DB_deviate))))/ (1 + M)
pval <- (1 + sum((sapply(sharp_null_scaledANCIII$permT, function(x) sum(x[["DB_deviate"]]))) <= 
                   (sum(sharp_null_scaledANCIII$obsT$DB_deviate))))/ (1 + M)
saveRDS(sharp_null_scaledANCIII, "readm30_sharp_null_scaledANCIII.rds")




