#!/bin/bash
#SBATCH -J set_maxes_gifs                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=8G                        # Memory per core
#SBATCH  --time=02:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH --partition standard
#SBATCH -o run_set_maxes_gifs-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

 
python set_maxes_gifs.py $1 $2 $3 $4 $5

# $1 type_m: biomass, zoop, chl, sigma, shannon
# $2 grazing type (5) 
# $3 euler directory ../simulations_euler_2/
# $4 78913 
# $5 87600


