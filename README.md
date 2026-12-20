Reproducing the simulations and real data analysis reported in
\`Randomization inference for stepped-wedge designs with noncompliance
with application to a palliative care pragmatic trial’
================

This repository contains code for the simulations and analyses in the
paper “Randomization inference for stepped-wedge designs with
noncompliance with application to a palliative care pragmatic trial”.

# Dependencies

Ensure that your system has the required software dependencies.

- R version 4.2.2 or higher

# Get started

First, clone the `stepped-wedge-noncompliance` repository onto your
machine into ~/code.

    git clone git@github.com:jzhang1937/stepped-wedge-noncompliance.git

# File descriptions

    `analysis/` contains R scripts and outputs pertaining to the data analysis (not reproducible as data is not publicly available).
    `figures/` contain figures plotted using scripts in `simulation_results/`.  
    `functions/` contain functions that implement the proposed methods and assist with simulations.
    `simulations/` contains R and bash scripts to reproduce the simulations.
    `simulation_results/` contains R scripts to plot figures and output tables.

# Simulations

## Simulation results and figures

Simulation results and figures are located in directories
`simulation/results` and `figures`, respectively.

To rerun the simulations, follow the steps in the next section.

## Run simulation scripts

Navigate to the stepped-wedge-noncompliance directory as all scripts
below must be executed from this directory. All simulations were run on
clusters, as running them locally is not feasible. For example, a single
iteration over all of the first set of simulations below took roughly 2
hours on a MacBook Pro with M4 chip running MacOS Sequoia 15.5.

The following were originally run on the Wharton HPC cluster:

    # ANCOVA and Horvitz-Thompson simulations:
    bash simulations/run_all_scripts.sh simulations/run_simulation.R

    # ivmodel simulations:
    Rscript simulations/get_seeds.R
    bash simulations/run_all_iv_model_scripts.sh simulations/run_simulation_split.R

The following were originally run on the UChicago DSI cluster:

    # Heavy-tailed simulations:
    bash simulations/run_all_scripts_heavy_tail.sh simulations/run_simulation_heavy_tail.R

    # average and scaled ANCOVA simulations:
    bash simulations/run_all_aggregate_scripts.sh simulations/run_simulation_aggregate.R

    # average and scaled ANCOVA heavy tail simulations:
    bash simulations/run_all_aggregate_scripts_heavy_tail.sh simulations/run_simulation_heavy_tail.R

## Create the simulation figures

Before creating the figures, please ensure that the working directory is
`stepped-wedge-noncompliance`. All simulation figures (Figures D.1-D.4,
Figures H.5-H.7) are placed in the `figures` directory and can be
produced using the following command:

    Rscript simulation_results/plot_figures.R

## Access raw tables

All tables pertaining to simulation results were generated using the
code from the `simulation_results/process_full_results.R` (Tables
D.2-D.4, H.5-H.6) and
`simulation_results/process_full_results_heavy_tail.R` (Tables
J.12-J.15) files, which print latex code to the console. They were then
edited manually for style and rounding for the manuscript.

# Reanalysis of the trial

The data is not available due to privacy reasons, but we provide a
facsimile dataset of fully synthetic data (`analysis/AnalysisFile.csv`).
The scripts used to generate results pertaining to the real data
analysis are located in/run inside the `analysis` folder. Since our
proposed methods are built on test inversion/root finding, the scripts
contain evaluations of deviates at specific values of parameters. These
evaluate to meaningful quantities (e.g. approximately 0, quantile of a
reference distribution) on the real data but will not on the synthetic
data. `analysis/exploratory_analyses.R` contains code for exploratory
analysis and the heuristic check (Figure 1 and Tables 1, 2, I.7).
`analysis/primary_analyses.R` and `analysis/readm30_analyses.R` contain
code for the ANCOVA and ivmodel analyses (Table 4).
`analysis/primary_analyses_aggregate.R` and
`analysis/readm30_analyses_aggregate.R` contain code for the average and
scaled ANCOVA analyses (Table 4). `analysis/ht_analyses.R` contains code
for the Horvitz-Thompson analyses (Table 4).
`analysis/sharp_null_analyses.R` and
`analysis/readm30_sharp_null_analyses.R` contain code for the sharp null
analyses (Tables 3 and I.8). `analysis/sensitivity_analysis_update.R`
contains code for the sensitivity analysis (Figure 2).
`analysis/primary_analyses_numerator_denominator.R` and
`analysis/readm30_analyses_denominator.R` contain code for the
first-stage and ITT analyses (Tables I.9 and I.10).
`analysis/aggregate_analyses_cluster_period_size.R` contains code for
the average and scaled ANCOVA analyses when also adjusting for
cluster-period size (Table I.11).
