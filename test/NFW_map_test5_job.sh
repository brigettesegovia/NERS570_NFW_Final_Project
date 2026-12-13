#!/bin/bash

#SBATCH --job-name=NFW_MAP
#SBATCH --mail-user=stumbarg@umich.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=2GB
#SBATCH --time=8:00:00
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard

module load linaro-forge/24.0.4

map --profile --output=test5_profile.map ./test5_map.exe >> run_sim_test5_map_log.txt 2>&1