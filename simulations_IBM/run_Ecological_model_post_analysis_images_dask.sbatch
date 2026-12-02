#!/bin/bash
#SBATCH -J Ecological_model_post_analysis_images_dask                              # Job name
#SBATCH -N1 --ntasks-per-node=3                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=6G                        # Memory per core
#SBATCH  --time=01:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o run_Ecological_model_post_analysis_images_dask-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

 
python Ecological_model_post_analysis_images_dask.py $1 $2 $3 $4 $5 $6 $7 $8 $9 ${10} ${11} ${12} ${13} ${14} ${15} ${16} ${17} ${18} ${19} ${20} ${21} ${22} ${23} ${24} ${25}

# $1 seed;
# $2 seasonality;
# $3 velocity field;
# $4 nutrients field;
# $5 temperature field;
# $6 light (0 or 1);
# $7 self shading (0 or 1);
# $8 transport (0 or 1);
# $9 number species per groups (I use 100);
# $10 initial biomass of a particle (determines the number of particles and when they divide):m0 minimun of 200000000.0 with transport, 5000000.0 for no transport;
# $11 number of years;
# $12 0:carrying capacity=N or 1:carrying capacity corrected ;
# $13 Grazing type;0= no grazing, 1=phytoplankton approximation; 2=generalist grazer
# $14 grazing rate
# $15 dz2
# $16 vol ref
# $17 number of years trajectories have been computed

# $18 year to plot
# $19 init
# $20 offset
# $21 step1 78913
# $22 setp2 87600
# $23 0 or 1, plot mean image with 1
# $24 0 or 1: compute PCA bray curtis
# $25 number of cores
