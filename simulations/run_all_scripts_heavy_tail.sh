#!/bin/bash
#
#SBATCH --mail-user=jeffzhang@cs.uchicago.edu
#SBATCH --mail-type=FAIL
#SBATCH --output=/home/jeffzhang/slurm/out/%j.%N.stdout
#SBATCH --error=/home/jeffzhang/slurm/out/%j.%N.stderr
#SBATCH --chdir=/home/jeffzhang/slurm
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=500
#SBATCH --time=15:00

# Check if the R script is provided as the first argument
if [ -z "$1" ]; then
  echo "Usage: $0 <full_or_relative_path_to_R_script>"
  exit 1
fi

# Get the R script from the first argument
R_SCRIPT="$1"

# Define the possible choices for each argument
ARG1_CHOICES=("I11J10" "I12J5" "I30J5" "I60J5" )
ARG2_CHOICES=("unadj_HT" "reg_adj_HT" "reg_adj_full_HT" "unadj_ANCOVA" "ANCOVAI" "ANCOVAIII" "adj_ivmodel" "unadj_ivmodel" "avg_unadj_ANCOVA" "avg_ANCOVAI" "avg_ANCOVAIII" "scaled_unadj_ANCOVA" "scaled_ANCOVAI" "scaled_ANCOVAIII")
ARG3_CHOICES=("TRUE")
ARG4_CHOICES=("1")

# Loop through all combinations of arg1, arg2, and arg3
for arg1 in "${ARG1_CHOICES[@]}"; do
  for arg2 in "${ARG2_CHOICES[@]}"; do
    for arg3 in "${ARG3_CHOICES[@]}"; do
      for arg4 in "${ARG4_CHOICES[@]}"; do
        # Run each combination in the background
        sbatch --mem-per-cpu=8G --time=12:00:00 --partition=general ~/code/stepped-wedge-noncompliance/simulations/run_r_script_args_slurm.sh "$R_SCRIPT" "$arg1" "$arg2" "$arg3" "$arg4"
      done
    done
  done
done

# Wait for all background jobs to finish
wait

echo "All jobs submitted."
