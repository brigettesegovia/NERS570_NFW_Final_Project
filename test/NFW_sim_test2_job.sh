#!/bin/bash

#SBATCH --job-name=NFW_sim_test
#SBATCH --mail-user=stumbarg@umich.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=5GB
#SBATCH --time=08:00:00
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard


# run test case - output results to log file
./test2.exe >> run_sim_test2_log.txt