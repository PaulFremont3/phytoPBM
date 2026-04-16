This directories stores trajectories and allows to merge `.nc` files into a single `.nc` for each day of the year. These merged `.nc` are used for simulations with many particles while the sets are used for simulation with a low number of particles to optimize computing time.

c++ dependencies: netcdf, iostream, vector, string

- run `sbatch run_concatenate_files.sbatch`
Outputs: `trajectories_na_eddies_K1000_2M_*day*.nc` day from 0 to 364, stores the 142 millions trajectories position (latitude, longitude and key) each day of the year
