# general code to run a simulation with uninformative cluster size.
args <- commandArgs(trailingOnly = TRUE)
cluster_period <- as.character(args[1])
method <- as.character(args[2])
informative <- as.logical(args[3])

# Stepped-wedge simulation
library(dplyr)
source("functions/simulation_helpers.R")
source("functions/estimator_helpers.R")
source("functions/estimators.R") 

# name
sim_name <- paste(cluster_period, method, informative, sep = "_")

# simulation parameters
# Simulation hyperparameters
compliance_intercept = -0.5 
inf_cluster_size = informative
if (inf_cluster_size) {
  compliance_factor = 6
} else {
  compliance_factor = 2.5
}
alpha = 0.05
n_iter = 1000
tol = 0.0001

# Cluster-period setup
IJ <- cluster_period
# Use gregexpr to find the positions of the numbers after I and J
I_position <- gregexpr("I\\d+", IJ)[[1]]
J_position <- gregexpr("J\\d+", IJ)[[1]]

# Extract the matched substrings
I_match <- regmatches(IJ, I_position)
J_match <- regmatches(IJ, J_position)

# Remove the "I" and "J" and convert to numeric
I_number <- as.numeric(sub("I", "", I_match))
J_number <- as.numeric(sub("J", "", J_match))

I = I_number
J = J_number
Ij = seq(0,I,I/(J+1))

# set seed for reproducibility
set.seed(123)

metrics <- c("true.lambda", "point.est", "DB.zero.deviate", "CR0.zero.deviate",
             "CR3.zero.deviate", "DB.deviate", "CR0.deviate", "CR3.deviate")
results <- array(data = NA, dim = c(length(cluster_period), length(metrics), 
                                    n_iter))
dimnames(results) <- list(
  Dimension1 = cluster_period,            
  Dimension2 = metrics,
  Dimension3 = seq(1:n_iter)  
)

if (method == "avg_unadj_ANCOVA") {
  method_function <- cluster_average_unadjusted_ANCOVA
} else if (method == "avg_ANCOVAI") {
  method_function <- cluster_average_ANCOVAI
} else if (method == "avg_ANCOVAIII") {
  method_function <- cluster_average_ANCOVAIII
} else if (method == "scaled_unadj_ANCOVA") {
  method_function <- cluster_scaled_unadjusted_ANCOVA
} else if (method == "scaled_ANCOVAI") {
  method_function <- cluster_scaled_ANCOVAI
} else if (method == "scaled_ANCOVAIII") {
  method_function <- cluster_scaled_ANCOVAIII
}

for (i in 1:n_iter){
  print(i)
  sim_data <- generate_data(I = I, J = J, Ij = Ij, 
                            compliance_intercept = compliance_intercept, 
                            compliance_factor = compliance_factor,
                            inf_cluster_size = inf_cluster_size)
  if (inf_cluster_size) {
    min_sim_data <- sim_data  |> 
      dplyr::select(cluster, period, X_ij1, X_ijk2, N_ij, treatment, outcome, D)
    compliers <- sim_data |> filter(compliance == 0 & period != 0 & period != (J+1))
  } else {
    min_sim_data <- sim_data  |> 
      dplyr::select(cluster, period, X_ij1, X_ijk2,  treatment, outcome, D)
    compliers <- sim_data |> filter(compliance == 0 & period != 0 & period != (J+1))
  }
  
  # true value of effect ratio
  true_lambda <- mean(compliers$Y_1 - compliers$Y_0)
  results[IJ,"true.lambda",i] <- true_lambda
  # test lambda = 0
  ER_zero <- effect_ratio_test(data = min_sim_data, 
                               test_function = method_function, lambda = 0)
  # deviates under zero
  results[IJ,"DB.zero.deviate",i] <- ER_zero$DB_deviate
  results[IJ,"CR0.zero.deviate",i] <- ER_zero$CR0_deviate
  results[IJ,"CR3.zero.deviate",i] <- ER_zero$CR3_deviate
  
  # test lambda = true lambda
  ER_true <- effect_ratio_test(data = min_sim_data, 
                               test_function = method_function, lambda = true_lambda)
  
  # deviates under zero
  results[IJ,"DB.deviate",i] <- ER_true$DB_deviate
  results[IJ,"CR0.deviate",i] <- ER_true$CR0_deviate
  results[IJ,"CR3.deviate",i] <- ER_true$CR3_deviate
  
  # point estimates
  results[IJ,"point.est",i] <- 
    effect_ratio_point_estimate(data = min_sim_data, 
                                test_function = method_function, 
                                tol = tol) 
}


results_dir <- paste0("simulations/results/", sim_name)
if (!dir.exists(results_dir)) dir.create(results_dir)
saveRDS(results, file = paste0(results_dir, "/", sim_name, "_results.rds"))



