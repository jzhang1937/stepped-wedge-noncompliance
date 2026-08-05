# conduct a stepped-wedge randomization test
stepped_wedge_FRT <- function(data, Ij = NA, M = 5000,
                              seed = 1234, verbose = TRUE,
                              test_statistic) {
  
  # number of clusters
  clusters <- as.integer(unique(data$cluster))
  I <- length(unique(data$cluster))
  # number of periods
  # assume periods numbered 0 thru J+1
  J <- max(data$period) - 1
  periods <- 1:J
  
  # initialize Ij
  if(is.na(Ij)) {
    result <- data %>%
      filter(treatment == 1 & period != 0 & period != (J+1)) %>%
      group_by(period) %>%
      summarise(unique_clusters = n_distinct(cluster))
    
    Ij <- result$unique_clusters
    
  }

  # observed test statistic
  obsT <- test_statistic(data)
  # permuted test statistic vector
  permT <- vector(mode = "list", M)
  set.seed(seed)
  for (m in 1:M) {
    if (m %% 10 == 0 & verbose) {
      print(m)
    }
    # permutation + rank
    perm_df <- tibble(
      cluster = sample(clusters),
      rank = seq_along(clusters)
    )
    
    # period lookup only for 1:J
    period_df <- tibble(
      period = periods,   # 1:J
      Ij = Ij
    )
    
    #  build treatment
    data_copy <- data %>%
      left_join(perm_df, by = "cluster") %>%
      left_join(period_df, by = "period") %>%
      mutate(
        treatment = case_when(
          period == 0      ~ 0L,               # deterministic pre
          period == J + 1  ~ 1L,               # deterministic post
          rank <= Ij       ~ 1L,               # stepped wedge rule
          TRUE             ~ 0L
        )
      ) 
    data_copy <- data_copy %>% dplyr::select(-c(rank, Ij))
    
    # permuted test statistic
    permT[[m]] <- test_statistic(data_copy)
    
  }
  return(list(permT = permT, obsT = obsT))
}


lmm_test_statistic <- function(data) {
  data <- data %>% mutate(period = as.factor(period)) %>% 
    mutate(cluster = as.factor(cluster))
  
  # Get all the column names except for 'outcome' and 'cluster'
  predictors <- setdiff(names(data), c("outcome", "cluster"))
  
  # Create the formula dynamically, adding random effects for 'cluster'
  formula <- as.formula(paste("outcome ~", paste(predictors, collapse = " + "), "+ (1 | cluster)"))
  
  # Fit the mixed-effects model using lmer
  lmm_model <- lmer(formula, data = data)
  
  # get summary
  coef_table <- summary(lmm_model)$coefficients
  
  
  # return t-value
  return(coef_table["treatment", "t value"])
  
}

lmm_cluster_time_test_statistic <- function(data) {
  data <- data %>% mutate(period = as.factor(period)) %>% 
    mutate(cluster = as.factor(cluster))
  
  # Get all the column names except for 'outcome' and 'cluster'
  predictors <- setdiff(names(data), c("outcome", "cluster"))
  
  # Create the formula dynamically, adding random effects for 'cluster'
  formula <- as.formula(paste("outcome ~", paste(predictors, collapse = " + "), "+ (1 | cluster:period)"))
  
  # Fit the mixed-effects model using lmer
  lmm_model <- lmer(formula, data = data)
  
  # get summary
  coef_table <- summary(lmm_model)$coefficients
  
  
  # return t-value
  return(coef_table["treatment", "t value"])
  
}


ANCOVAI_test_statistic <- function(data) {
  data <- data %>% mutate(period = as.factor(period)) %>% 
    mutate(cluster = as.factor(cluster))
  
  # Get all the column names except for 'outcome' and 'cluster'
  predictors <- setdiff(names(data), c("outcome", "cluster"))
  
  # Create the formula dynamically, adding random effects for 'cluster'
  formula <- as.formula(paste("outcome ~", paste(predictors, collapse = " + "), "+ (1 | cluster:period)"))
  
  # Fit the mixed-effects model using lmer
  lmm_model <- lmer(formula, data = data)
  
  # get summary
  coef_table <- summary(lmm_model)$coefficients
  
  
  # return t-value
  return(coef_table["treatment", "t value"])
  
}

ANCOVAI_DB <- function(data, Ij = NA, estimand = "ind",
                    alpha = 0.05) {
  # number of clusters
  clusters <- as.integer(unique(data$cluster))
  I <- length(unique(data$cluster))
  # number of periods
  # assume periods numbered 0 thru J+1
  J <- max(data$period) - 1
  periods <- 1:J
  
  # initialize Ij
  if(is.na(Ij)) {
    result <- data %>%
      filter(treatment == 1 & period != 0 & period != (J+1)) %>%
      group_by(period) %>%
      summarise(unique_clusters = n_distinct(cluster))
    Ij <- result$unique_clusters
    
  }
  
  I_tr_seq <- Ij
  I_ct_seq <- I-I_tr_seq
  I_a <- I/(J+1)
  
  if (estimand == "ind") {
    data$weights <- rep(1, nrow(data))
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(cluster, period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  }
  
  # discard pre and post rollout periods
  data_middle <- data %>% filter(period != 0 & period != (J+1))
  
  # make schedule column as needed for variance estimation
  data_middle <- data_middle %>%
    group_by(cluster) %>%
    mutate(schedule = ifelse(any(treatment == 1), min(period[treatment == 1]), J + 1)) %>%
    ungroup()
  
  # Get the names of the original covariate columns
  original_cols <- colnames(data_middle)[!(colnames(data_middle) %in% 
                                             c("cluster", "period", "weights", 
                                               "treatment", "outcome", "schedule"))]
  
  # Create a list of centered column names
  centered_cols <- paste0("centered_", original_cols)
  
  # make mean covariate columns and the centered covariate columns
  data_middle <- data_middle %>%
    group_by(period) %>%
    mutate(across(all_of(original_cols), 
                  ~ weighted.mean(.x, weights, na.rm = TRUE), 
                  .names = "weighted_mean_{col}")) %>%
    mutate(across(all_of(original_cols), 
                  ~ .x - get(paste0("weighted_mean_", cur_column())), 
                  .names = "centered_{col}")) %>%
    dplyr::select(all_of(centered_cols), cluster, period, weights, treatment, outcome, schedule) %>%
    ungroup()
  
  # Convert period to a factor if it's not already
  data_middle$period <- as.factor(data_middle$period)
  
  # Create dummy variables for period
  dummy_period <- model.matrix(~ period - 1, data = data_middle)
  
  # Get the names of the period dummy variables
  period_vars <- colnames(dummy_period)
  
  # Create the interaction terms
  interaction_terms <- paste(period_vars, "treatment", sep = ":")
  
  # Get the names of the centered covariate terms
  centered_column_names <- data_middle %>%
    dplyr::select(starts_with("centered_")) %>%
    names()
  
  # Combine the period dummy variables and interaction terms
  all_terms <- c(centered_column_names, period_vars, interaction_terms)
  
  # Add the dummy variables to the original data frame
  data_middle <- cbind(data_middle, dummy_period)
  
  # fit linear model
  # Dynamically create the formula
  formula <- as.formula(paste("outcome ~", paste(all_terms, collapse = " + "), "- 1"))
  
  # Run the regression model with the dynamically created formula
  model <- lm(formula, weights = weights, data = data_middle)
  
  # reconvert period to numeric
  data_middle$period <- as.numeric(as.character(data_middle$period))
  
  # compute the point estimate
  x_size <- length(centered_column_names)
  varpi <- tapply(data_middle$weights, data_middle$period, sum) / sum(data_middle$weights)
  point_estimate <- coef(model)[(x_size + J+1):(x_size + 2*J)]%*%varpi
  
  # variance estimation
  ind_mat <- cbind(data_middle[,period_vars],
                   data_middle$treatment*data_middle[,period_vars])
  
  res_x <- residuals(model) + as.matrix(ind_mat) %*% coef(model)[-(1:x_size)]
  
  covDB <- plug_in_cov(data = data_middle, residual = res_x, 
                       weights = data_middle$weights, I = I, J = J,
                       I_tr_seq = I_tr_seq, I_ct_seq = I_ct_seq, I_a = I_a) 
  DB_sd_estimate <- sqrt(c(varpi %*% covDB %*% varpi))
  
  return(list(est = point_estimate, DB_sd_est = DB_sd_estimate, 
              DB_deviate = point_estimate / DB_sd_estimate,
              DB_CI = c(point_estimate - qnorm(1 - alpha / 2) * DB_sd_estimate, 
                        point_estimate + qnorm(1 - alpha / 2) * DB_sd_estimate)))
}



# implement ANCOVAIII from Chen and Li
ANCOVAIII_DB <- function(data, Ij = NA, estimand = "ind",
                      alpha = 0.05) {
  # number of clusters
  clusters <- as.integer(unique(data$cluster))
  I <- length(unique(data$cluster))
  # number of periods
  # assume periods numbered 0 thru J+1
  J <- max(data$period) - 1
  periods <- 1:J
  
  # initialize Ij
  if(is.na(Ij)) {
    result <- data %>%
      filter(treatment == 1 & period != 0 & period != (J+1)) %>%
      group_by(period) %>%
      summarise(unique_clusters = n_distinct(cluster))
    Ij <- result$unique_clusters
    
  }
  
  I_tr_seq <- Ij
  I_ct_seq <- I-I_tr_seq
  I_a <- I/(J+1)
  
  if (estimand == "ind") {
    data$weights <- rep(1, nrow(data))
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(cluster, period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  }
  
  # discard pre and post rollout periods
  data_middle <- data %>% filter(period != 0 & period != (J+1))
  
  # make schedule column as needed for variance estimation
  data_middle <- data_middle %>%
    group_by(cluster) %>%
    mutate(schedule = ifelse(any(treatment == 1), min(period[treatment == 1]), J + 1)) %>%
    ungroup()
  
  # Get the names of the original covariate columns
  original_cols <- colnames(data_middle)[!(colnames(data_middle) %in% 
                                             c("cluster", "period", "weights", 
                                               "treatment", "outcome", "schedule"))]
  
  # Create a list of centered column names
  centered_cols <- paste0("centered_", original_cols)
  
  # make mean covariate columns and the centered covariate columns
  data_middle <- data_middle %>%
    group_by(period) %>%
    mutate(across(all_of(original_cols), 
                  ~ weighted.mean(.x, weights, na.rm = TRUE), 
                  .names = "weighted_mean_{col}")) %>%
    mutate(across(all_of(original_cols), 
                  ~ .x - get(paste0("weighted_mean_", cur_column())), 
                  .names = "centered_{col}")) %>%
    dplyr::select(all_of(centered_cols), cluster, period, weights, treatment, outcome, schedule) %>%
    ungroup()
  
  # Convert period to a factor if it's not already
  data_middle$period <- as.factor(data_middle$period)
  
  # Create dummy variables for period
  dummy_period <- model.matrix(~ period - 1, data = data_middle)
  
  # Get the names of the period dummy variables
  period_vars <- colnames(dummy_period)
  
  # Create the interaction terms
  interaction_terms <- paste(period_vars, "treatment", sep = ":")
  
  # Get the names of the centered covariate terms
  centered_column_names <- data_middle %>%
    dplyr::select(starts_with("centered_")) %>%
    names()
  
  # Create covariate interaction terms
  covariate_interaction_terms <- paste(centered_column_names, "treatment", sep = ":")
  
  # Combine the period dummy variables and interaction terms
  all_terms <- c(centered_column_names, covariate_interaction_terms, period_vars, interaction_terms)
  
  # Add the dummy variables to the original data frame
  data_middle <- cbind(data_middle, dummy_period)
  
  # fit linear model
  # Dynamically create the formula
  formula <- as.formula(paste("outcome ~", paste(all_terms, collapse = " + "), "- 1"))
  
  # Run the regression model with the dynamically created formula
  model <- lm(formula, weights = weights, data = data_middle)
  
  # reconvert period to numeric
  data_middle$period <- as.numeric(as.character(data_middle$period))
  
  # compute the point estimate
  x_size <- length(centered_column_names)
  varpi <- tapply(data_middle$weights, data_middle$period, sum) / sum(data_middle$weights)
  point_estimate <- coef(model)[(2 * x_size + J+1):(2 * x_size + 2*J)]%*%varpi
  
  # variance estimation
  ind_mat <- cbind(data_middle[,period_vars],
                   data_middle$treatment*data_middle[,period_vars])
  
  res_x <- residuals(model) + as.matrix(ind_mat) %*% coef(model)[-(1:(2 * x_size))]
  
  covDB <- plug_in_cov(data = data_middle, residual = res_x, 
                       weights = data_middle$weights, I = I, J = J,
                       I_tr_seq = I_tr_seq, I_ct_seq = I_ct_seq, I_a = I_a) 
  DB_sd_estimate <- sqrt(c(varpi %*% covDB %*% varpi))
  

  
  return(list(est = point_estimate, DB_sd_est = DB_sd_estimate, 
              DB_deviate = point_estimate / DB_sd_estimate,
              DB_CI = c(point_estimate - qnorm(1 - alpha / 2) * DB_sd_estimate, 
                        point_estimate + qnorm(1 - alpha / 2) * DB_sd_estimate)))
}

unadjusted_ANCOVA_DB <- function(data, Ij = NA, estimand = "ind",
                              alpha = 0.05, variance = "DB") {
  # number of clusters
  clusters <- as.integer(unique(data$cluster))
  I <- length(unique(data$cluster))
  # number of periods
  # assume periods numbered 0 thru J+1
  J <- max(data$period) - 1
  periods <- 1:J
  
  # initialize Ij
  if(is.na(Ij)) {
    result <- data %>%
      filter(treatment == 1 & period != 0 & period != (J+1)) %>%
      group_by(period) %>%
      summarise(unique_clusters = n_distinct(cluster))
    Ij <- result$unique_clusters
    
  }
  
  I_tr_seq <- Ij
  I_ct_seq <- I-I_tr_seq
  I_a <- I/(J+1)
  
  if (estimand == "ind") {
    data$weights <- rep(1, nrow(data))
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(cluster, period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  } else if (estimand == "cell") {
    data <- data %>%
      group_by(period) %>%
      mutate(weights = 1 / n()) %>%
      ungroup()
    
  }
  
  # discard pre and post rollout periods
  data_middle <- data %>% filter(period != 0 & period != (J+1))
  
  # make schedule column as needed for variance estimation
  data_middle <- data_middle %>%
    group_by(cluster) %>%
    mutate(schedule = ifelse(any(treatment == 1), min(period[treatment == 1]), J + 1)) %>%
    ungroup()
  
  # Convert period to a factor if it's not already
  data_middle$period <- as.factor(data_middle$period)
  
  # Create dummy variables for period
  dummy_period <- model.matrix(~ period - 1, data = data_middle)
  
  # Get the names of the period dummy variables
  period_vars <- colnames(dummy_period)
  
  # Create the interaction terms
  interaction_terms <- paste(period_vars, "treatment", sep = ":")
  
  # Combine the period dummy variables and interaction terms
  all_terms <- c(period_vars, interaction_terms)
  
  # Add the dummy variables to the original data frame
  data_middle <- cbind(data_middle, dummy_period)
  
  # fit linear model
  # Dynamically create the formula
  formula <- as.formula(paste("outcome ~", paste(all_terms, collapse = " + "), "- 1"))
  
  # Run the regression model with the dynamically created formula
  model <- lm(formula, weights = weights, data = data_middle)
  
  # reconvert period to numeric
  data_middle$period <- as.numeric(as.character(data_middle$period))
  
  # compute the point estimate
  varpi <- tapply(data_middle$weights, data_middle$period, sum) / sum(data_middle$weights)
  point_estimate <- coef(model)[(J+1):(2*J)]%*%varpi
  
  # variance estimation
  ind_mat <- cbind(data_middle[,period_vars],
                   data_middle$treatment*data_middle[,period_vars])
  
  res_x <- residuals(model) + as.matrix(ind_mat) %*% coef(model)
  
  covDB <- plug_in_cov(data = data_middle, residual = res_x, 
                       weights = data_middle$weights, I = I, J = J,
                       I_tr_seq = I_tr_seq, I_ct_seq = I_ct_seq, I_a = I_a) 
  DB_sd_estimate <- sqrt(c(varpi %*% covDB %*% varpi))
  
  return(list(est = point_estimate, DB_sd_est = DB_sd_estimate, 
              DB_deviate = point_estimate / DB_sd_estimate,
              DB_CI = c(point_estimate - qnorm(1 - alpha / 2) * DB_sd_estimate, 
                        point_estimate + qnorm(1 - alpha / 2) * DB_sd_estimate)))
}



