#!/bin/bash
#SBATCH -J save_nc_files                            # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=20G                        # Memory per core
#SBATCH  --time=00:45:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o save_nc_files-%j.out          # Combined output and error messages file


python save_nc_files.py $1 $2 $3 $4 $5 $6

#parameters
# $1 field _na_eddies_
# $2 nyears 1
# $3 npart 2M
# $4 K 1000
# $5 setx
# $6 seed x (of setx)
