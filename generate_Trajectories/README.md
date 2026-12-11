In this folder, you can pre-generate trajectories of the IBM model. Note that this require a large amount of storage (~ 3 TB).

python dependencies: parcels and dependencies (https://github.com/Parcels-code/Parcels), argparse, numpy, math, pytest, datetime, os, unittest, netCDF4, ppft, operator, random, time, matplotlib, pickle, sys, xarray, shutil 
  
environment: environment_parcels.yml (in the main folder)

## 1. Generate velocity field, sunshine duration (ssd), radiation and eddies nutrients fields
- Run `python double_gyre_na_new.py`  
Outputs: 
  - `double_gyre_na_eddies_U.nc`, `double_gyre_na_eddies_U.nc`: velocity field
  - `Nut_field_log_phi_na_eddies_alone_max2_min-005_*day*.txt`: eddies nutrient field, day between 0 and 364
  - `Rad_field_na_season1year_*day*.txt`: radiation field, day between 0 and 364
  - `SSD_field_na_season1year_*day*.txt`: sunshine duration, day between 0 and 364
- create directories to store SSD and Rad: `mkdir ../Radiations` and  `mkdir ../SSD`
- move Rad and SSD files to their respective folders: `mv Rad*txt ../Radiations` and  `mv SSD*txt ../SSD`

## 2. Generate trajectories
- create a directory to store .zarr trajectories: `mkdir traj_zarr/`  
- generate 71 sets of 2 million particle trajectories for 1 year.   
  run 71 times `sbatch run_Trajectories_double_gyre_par.sbatch _na_eddies_ 1  2M 1000 setx x` x from 0 to 70  
  for each run, this will ouput a .zarr directory: `double_gyre_na_eddies_latlon_*setx*_1.0_2M.zarr`  setx from set0 to set70  
- Note: practically, to avoid using too much storage, you can generate 5 to 10 .zarr at a time, store as .nc and delete the .zarr (`sbatch run_remove_traj_zarr.sbatch _na_eddies_ 1000 setx 1.0 2M`)  
  
## 3. Save trajectories as `.nc` files
- create a directory to store .nc files: mkdir `traj_nc`
-  save as `.nc` files
  run 71 times `sbatch run_save_nc_files.sbatch _na_eddies_ 1 2M 1000 setx x` x from 0 to 70
  Outputs:
  - `double_gyre_na_eddies_K1000_lat_*setx*_1.0_2M_*day*.nc` setx from set0 to set70, day from 0 to 364, latitude
  - `double_gyre_na_eddies_K1000_lon_*setx*_1.0_2M_*day*.nc` setx from set0 to set70, day from 0 to 364, longitude
- move outputs in their respective `Trajectories` folder.
  - for x in 0..70: `mv double_gyre_na_eddies_K1000_lat_set*x*_1.0_2M_*.nc ../Trajectories/trajectories_na_eddies_K1000_2M_set*x*/` 
  

