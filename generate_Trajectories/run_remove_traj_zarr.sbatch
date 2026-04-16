#!/bin/bash
#SBATCH -J remove_traj_zarr                              # Job name
#SBATCH -N1 --ntasks-per-node=1                 # Number of nodes and cores per node required
#SBATCH --mem-per-cpu=2G                        # Memory per core
#SBATCH  --time=00:05:00                        # Duration of the job (Ex: 10 mins)
#SBATCH -o remove_traj_zarr-%j.out                        # Combined output and error messages file

./remove_traj_zarr.sh $1 $2 $3 $4 $5

# $1 _na_eddies_
# $2 1000
# $3 setx
# $4 1.0
# $5 2M
