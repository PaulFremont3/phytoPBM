This directory is to run and post process Euler model simulations (post analysis steps after 3. should be performed after running IBM simulations and post analysis up to point 4 in `simulations_IBM/`)

c++ dependencies: gcc/11.3.0, netcdf-cxx/gcc/11.3.0/, openmpi/gcc/11.3.0/zen2/, fstream, vector, cstdlib, iostream, map, algorithm, iterator, cstring, string, set, omp.h, cmath, netcdf, chrono, iostream, sstream, mpi.h, robin_hood.h

For each point below, the tutorial describes first the procedure for 
- running the full analysis (in this case you need to run all the simualtions to have all outputs)
- a single reference simulation example for which the data is provided in the zenodo archive

## 1. Compile the c++ main code
run `make`  (Makefile is provided)
Note: .exe is already provided so you can skip this step

## 2. run simulations
- create necessary directories for outputs: `mkdir biomass/  chl_matrices/  follow_B/  follow_Z/  im_seq/ richness_im/  shannon/  sigma/  species_matrices/  zoop_matrices/`
### 2.1. Full study
- run simulations: `./run_simulations_euler.sh`: longest simulations runs for around 3 days
- run sensitivity simulations: `./run_simulations_euler_sensitivity.sh`: longest simulations runs for around 3 days
- Outputs: .txt files above directories and others in the main folder
### 2.2 Reference simulation
- run reference simulation: `sbatch run_double_gyre_ecological_model_north_atlantic_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 1 0 0.1 0 `
Note: this step can be skipped: model data provided in the zenodo archive

## 3. run post analysis: time series
### 3.1. Full study
- run `./run_post_an_euler.sh`
- run `./run_post_an_sensitivity_euler.sh`
- Outputs:
  - pdfs of time series: `global_concentrations*pdf`
  - pdfs of trade offs: `*trade_off*pdf`
### 3.2 Reference simulation
- run post analysis for the reference simulation: `sbatch run_Ecological_model_post_analysis_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 1 0 9 0.1 0`

## 4. run post analysis: maps
### 4.1. Full study
-  run `./run_post_an_images_euler.sh`
-  run `./run_post_an_images_sensitivity_euler.sh`
-  Outputs:
  - `.png` in above created directories
  - mean images (yearly averages): `*variable*_mean_*pdf`, for variable in biomass, CHL, im_mean (dominant species), richness, shannon, sigma
### 4.2 Reference simulation
- run post analysis (maps) for the reference simulation: `sbatch run_Ecological_model_post_analysis_images_dask_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 1 0 9 0.1 0 78913 87600 1 0 3`

## 5. create gifs
### 5.1. Full study
- run `./run_gifs_euler.sh`
- Output: gifs: `*variable*_*.gif` for variable in biomass, dominant_species, richness, shannon
### 5.2 Reference simulation
- run gifs for the reference simulation: `sbatch run_make_gif_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 1 0 9 10 3.04 0 0`
