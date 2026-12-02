#!/bin/bash
#SBATCH -J make_gif                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=4G                        # Memory per core
#SBATCH  --time=24:00:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o run_make_gif_euler-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

 
python make_gif_euler.py $1 $2 $3 $4 $5 $6 $7 $8 $9 ${10} ${11} ${12} ${13} ${14} ${15} ${16} ${17} ${18} ${19} ${20} ${21} ${22}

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
# $16 vref
# $17 transport integration type 0: with bio, 1: 24 step every day after bio

# $18 year0
# $19 year1
# $20 offset
# $21 pca gif or not
# $22 add_title # for invasion gif, 0: no title added

