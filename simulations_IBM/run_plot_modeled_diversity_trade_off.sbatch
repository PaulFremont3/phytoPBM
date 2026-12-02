#!/bin/bash
#SBATCH -J plot_modeled_diversity_trade_off                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=1G                        # Memory per core
#SBATCH  --time=00:10:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o run_plot_modeled_diversity_trade_off-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

Rscript plot_modeled_diversity_trade_off.R $1 $2 $3 $4

# $1 nyear of simu;
# $2 grazing type
# $3 grazing rate
# $4 type: richness or shannon

