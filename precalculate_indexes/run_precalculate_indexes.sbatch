#!/bin/bash
#SBATCH -J precalculate_indexes                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --cpus-per-task=1                              # Set OpenMP threads (adjust as needed)
#SBATCH --mem-per-cpu=4G                        # Memory per core
#SBATCH -p standard
#SBATCH  --time=24:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o run_precalculate_indexes_%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

./precalculate_indexes.exe
