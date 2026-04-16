#!/bin/bash
#SBATCH -J variables_extraction                              # Job name
#SBATCH --account=gts-jweitz3-biocluster        # charge account
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=20G                        # Memory per core
#SBATCH  --time=06:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o variables_extraction-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont3@gatech.edu       # E-mail address for notifications

module load r/4.2.1-bio
Rscript variables_extraction.R $1 $2 $3 $4 $5
