In this folder, after running trajectories, you will pre-calculate the grid indices of each particles along their trajectories (this step allows to speed up future simulations: grid index does not have to be calculated each time)

c++ dependencies: gcc/11.3.0, netcdf-cxx/gcc/11.3.0/, fstream, vector, cstdlib, iostream, map, algorithm, iterator, random, cstring, string, set, omp.h, cmath, netcdf, chrono, sstream

- Run `sbatch run_precalculate_indexes.sbatch`  
Outputs: `double_gyre_na_eddies_K1000_key_set*setx*_1.0_2M_*day*.nc"` setx in 0 to 70 and day from 0 to 364, they are directly placed in their respective `Trajectories/` folders
