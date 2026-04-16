#!/bin/bash
#SBATCH -J add_eddies_nutrients                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=4G                        # Memory per core
#SBATCH  --time=06:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o add_eddies_nutrients-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

module load r/4.2.1-bio
Rscript add_eddies_nutrients.R $1 $2 $3
# $1 = na2
# $2 = max08_min-01
# $3 = na2
