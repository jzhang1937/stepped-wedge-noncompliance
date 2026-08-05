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
machine.

    git clone git@github.com:jzhang1937/stepped-wedge-noncompliance.git

# File descriptions

    `estimators.R`, `estimator_helpers.R`, and `sharp_null.R` contain functions implementing the proposed methods.
    `simulation_helpers.R` and `get_seeds.R` are scripts needed to run the simulations.
    `simulations/` contains R and bash scripts to reproduce the simulations.
    `analysis/` contains R scripts and outputs pertaining to the data analysis (not reproducible as data is not publicly available).

# Simulations

## Simulation results and figures

Simulation results and figures are located in directories
`simulation/results` and `figures`, respectively.

If you would like to rerun the simulations from scratch, follow the
steps in the next section.

## Run simulation scripts

Navigate to the stepped-wedge-noncompliance directory. All scripts below
must be executed from this directory.

These commands are for the simulation results in the first version of
the paper and were run on the Wharton HPC Cluster.

    # ANCOVA and Horvitz-Thompson simulations:
    qsub simulations/run_all_scripts.sh simulations/run_simulation.R

    # ivmodel simulations:
    Rscript get_seeds.R
    qsub simulations/run_all_iv_model_scripts.sh simulations/run_simulation_split.R

These commands are for the simulation results added in the second
version of the paper and were run on the UChicago DSI Cluster.

    # Heavy-tailed simulations:
    sbatch simulations/run_all_scripts_heavy_tail.sh simulations/run_simulation_heavy_tail.R

    # average and scaled ANCOVA simulations:
    sbatch simulations/run_all_aggregate_scripts.sh simulations/run_simulation_aggregate.R

    # average and scaled ANCOVA heavy tail simulations:
    sbatch simulations/run_all_aggregate_scripts_heavy_tail.sh simulations/run_simulation_heavy_tail.R

## Create the simulation figures

Before creating the figures, please ensure that the working directory is
`stepped-wedge-noncompliance`. All simulation figures are placed in the
`figures` directory and can be produced using the following command:

    Rscript plot_figures.R

## Access raw tables

All tables pertaining to simulation results were generated using the
code from the `process_full_results.R` and
`process_full_results_heavy_tail.R` files, which print latex to the
console. They were then edited manually for style and rounding for the
manuscript.

# Reanalysis of the trial

The data is not available due to privacy reasons, but we provide the
scripts used to generate results pertaining to the real data analysis in
the `analysis` folder. `analysis/exploratory_analyses.R` contains code
for Figure 1 and Tables 1 and 2. `analysis/primary_analyses.R` and
`analysis/readm30_analyses.R` contain code for the ANCOVA and ivmodel
analyses (Table 4). `analysis/primary_analyses_aggregate.R` and
`analysis/readm30_analyses_aggregate.R` contain code for the average and
scaled ANCOVA analyses (Table 4). `analysis/sharp_null_analyses.R` and
`analysis/readm30_sharp_null_analyses.R` contain code for the sharp null
analyses (Table 3). `analysis/sensitivity_analysis.R` contains code for
the sensitivity analysis (Figure 2).
