#!/bin/bash
#SBATCH -J Trajectories_double_gyre                              # Job name
#SBATCH -n 1
#SBATCH --ntasks=10
#SBATCH --mem-per-cpu=3G                        # Memory per core
#SBATCH  --time=96:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o Trajectories_double_gyre-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

mpirun --oversubscribe -np 10 python Trajectories_double_gyre_day.py $1 $2 $3 $4 $5 $6

#parameters
# $1 field _na_eddies_
# $2 nyears 10
# $3 npart 2M
# $4 K 100 1000 or 10000
# $5 setx
# $6 seed x (of setx)
