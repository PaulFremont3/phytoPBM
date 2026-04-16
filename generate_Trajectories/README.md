In this folder, you can pre-generate trajectories of the IBN model. Note that this require a large amount of storage (~ 3 TB).

python dependencies: parcels and dependencies (https://github.com/Parcels-code/Parcels), argparse, numpy, math, pytest, datetime, os, unittest, netCDF4, ppft, operator, random, time, matplotlib, pickle, sys, xarray, shutil

## 1. Generate velocity field and associated eddies nutrients
- Run `python double_gyre_na_new.py`
Outputs: 
  - `double_gyre_na_eddies_U.nc`, `double_gyre_na_eddies_U.nc`: velocity field
  - `Nut_field_log_phi_na_eddies_alone_max2_min-005_*day*.txt`: eddies nutrient field, day between 0 and 364
  - `Rad_field_na_season1year_*day*.txt`: radiation field, day between 0 and 364
  - `SSD_field_na_season1year_*day*.txt`: sunshine duration, day between 0 and 364

## 2. Generate trajectories
- generate 71 sets of 2 million particle trajectories for 1 year.   
  run 71 times `sbatch run_Trajectories_double_gyre_par.sbatch _na_eddies_ 1  2M 1000 setx x` x from 0 to 70  
  for each run, this will ouput a .zarr directory: `double_gyre_na_eddies_latlon_*setx*_1.0_2M.zarr`  
-  save as `.nc` files
  
## 3. Save trajectories as `.nc` files
