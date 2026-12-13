#!/bin/bash

#SBATCH --job-name=NFW_valgrind
#SBATCH --mail-user=stumbarg@umich.edu
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --cpus-per-task=1
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --mem-per-cpu=8GB
#SBATCH --time=08:00:00
#SBATCH --account=ners570f26_class
#SBATCH --partition=standard

# Load Valgrind
module load Bioinformatics
module load valgrind/3.20.0-myhk3z2

# Run simulation through Valgrind
valgrind --tool=memcheck --leak-check=full --show-leak-kinds=all --track-origins=yes --log-file=valgrind_test1.log ./test1_valgrind.exe >> run_sim_test1_valgrind_log.txt 2>&1