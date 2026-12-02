#!/bin/bash
#SBATCH -J double_gyre_ecological_model_north_atlantic                              # Job name
#SBATCH -N 1                                             # Number of nodes
#SBATCH --ntasks-per-node=1                              # Number of MPI ranks (adjust)
#SBATCH --cpus-per-task=8                                # Number of OpenMP threads per rank
#SBATCH --mem-per-cpu=7G                                 # Memory per CPU core
#SBATCH -p standard
#SBATCH  --time=168:00:00                        # Duration of the job (Ex: 10 mins) 336 for serial queue
#SBATCH -o run_double_gyre_ecological_model_north_atlantic-%j.out                        # Combined output and error messages file
#SBATCH --mail-type=BEGIN,END,FAIL              # Mail preferences
#SBATCH --mail-user=pfremont@umd.edu       # E-mail address for notifications

# Set OpenMP environment variables
export OMP_NUM_THREADS=$SLURM_CPUS_PER_TASK

#export HDF5_DISABLE_ERROR_STACK=2

#g++ double_gyre_ecological_model_north_atlantic.cpp -o double_gyre_ecological_model_north_atlantic.exe -lnetcdf_c++4 
./double_gyre_ecological_model_north_atlantic.exe $1 $2 $3 $4 $5 $6 $7 $8 $9 ${10} ${11} ${12} ${13} ${14} ${15} ${16} ${17} ${18} ${19} ${20} ${21} ${22}
# $1 seed;
# $2 velocity field;
# $3 number of years;
# $4 seasonality;
# $5 Number of trajectories;
# $6 temperature field;
# $7 nutrients field;
# $8 light (0 or 1);
# $9 self shading (0 or 1);
# $10 transport (0 or 1);
# $11 number species per groups (I use 100);
# $12 initial biomass of a particle (determines the number of particles and when they divide):m0 minimun of 200000000.0 with transport, 5000000.0 for no transport;
# $13 0:carrying capacity=N or 1:carrying capacity corrected ;
# $14 Grazing type;0= no grazing, 1=phytoplankton approximation; 2=generalist grazer lokta volterra; 4=generalist grazer holling type II; 5=generalist grazer holling type III;
# $15 grazing rate
# $16 quadratic mortality of zoop
# $17 volume of reference for particle death
# $18 number of years trajectories have been computed
# $19 number of files of traj to use (decides whether it will run openMP), use 1 for openMP run
# $20 initial biomass of each species
# $21 offset start day
# $22 record traj or no (1 or 0)
