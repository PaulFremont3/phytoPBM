This directory is to run and post process IBM simulations (post analysis steps after should be performed after running eulerian simulations)

c++ dependencies: gcc/11.3.0, netcdf-cxx/gcc/11.3.0/, openmpi/gcc/11.3.0/zen2/, fstream, vector, cstdlib, iostream, map, algorithm, iterator, cstring, string, set, omp.h, cmath, netcdf, chrono, iostream, sstream, mpi.h, robin_hood.h

For each point below, the tutorial describes first the procedure for 
- running the full analysis (in this case you need to run all the simualtions to have all outputs)
- a single reference simulation example for which the data is provided in the zenodo archive (`https://doi.org/10.5281/zenodo.19672455`)

## 1. Compile the c++ main code
run `make`  (Makefile is provided)
Note: .exe is already provided so you can skip this step

## 2. Run simulations
- create necessary directories for outputs: `mkdir biomass/  chl_matrices/  follow_B/  follow_Z/  im_seq/ richness_im/  shannon/  sigma/  species_matrices/  zoop_matrices/`
### 2.1. Full study
- run simulations: `./run_simulations.sh`: longest simulations runs for around 5 days
- run sensitivity simulations: `./run_simulations_sensitivity.sh`: longest simulations runs for around 5 days
- Outputs: .txt files in above directories and others in the main folder
### 2.2. Reference simulation
- run the reference simulation: `sbatch run_double_gyre_ecological_model_north_atlantic_par_hm.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 2500000.0 1 5 1.0 0.45 1 1.0 1 0.1 0 1`
- Outputs: .txt files in above directories and others in the main folder  
Note: this step can be skipped (output files provided in the zenodo archive)

## 3. Run post analysis: time series
### 3.1. Full study
- run `./run_post_an.sh`
- run `./run_post_an_sensitivity.sh`
- Outputs:
  - pdfs of time series: `global_concentrations*pdf`
  - pdfs of trade offs: `*trade_off*pdf`
### 3.2. Reference simulation
- run the post analysis for the reference simulation: `sbatch run_Ecological_model_post_analysis.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 2500000 10 1 5 1.0 0.45 1 1.0 9 0.1 0` 

## 4. Find value ranges across euler and IBM simulations for maps
- run `sbatch run_set_maxes_gifs.sbatch *variable* 5 ../simulations_Euler/ 78913 87600` for variable in biomass, zoop, chl, sigma, shannon
- Outputs: `max_*variable*.txt` for variable in biomass, zoop, chl, sigma, shannon  
Note: this step can be skipped (output files provided) 

## 5. Run post analysis: maps
### 5.1. Full study
-  run `./run_post_an_images.sh`
-  run `./run_post_an_images_sensitivity.sh`
-  Outputs:
  - `.png` in above created directories
  - mean images (yearly averages): `*variable*_mean_*pdf`, for variable in biomass, CHL, im_mean (dominant species), richness, shannon, sigma
- run `python make_maps_scaled.py`, outputs: `*variable*_comparisons.pdf` , for variable in Biomass, CHL, Richness, Shannon, sigma
### 5.2. Reference simulation
- run the post analysis (maps) for the reference simulation: `sbatch run_Ecological_model_post_analysis_images_dask.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 2500000 10 1 5 1.0 0.45 1 1.0 9 0.1 0 78913 87600 1 0 3`

## 6. Generate gifs
### 6.1. Full study
- run `./run_gifs.sh`
- Output: gifs: `*variable*_*.gif` for variable in biomass, dominant_species, richness, shannon
### 6.2. Reference simulation
- Generate gifs for the reference simulation: `sbatch run_make_gif.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 2500000 10 1 5 1.0 0.45 1 1.0 9 10 3.04 0 0`

## 7. Richness and diversity Euler vs IBM analysis (full study only)
- run `sbatch run_plot_modeled_diversity_trade_off.sbatch 10 5 1.0 *variable*` for variable in shannon, richness
- Outputs: pdf files `modeled_*pdf`

## 8. Lagrangian analysis
### 8.1. Full study
- run `./run_lagrangian_all.sh`
- Output: pdfs: `lagrangian*_*.pdf`
### 8.2. Reference simulation
- Generate pdfs for the reference simulation: `sbatch run_lagrangian_analysis.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 2500000 10 1 5 1.0 0.45 1 1.0 0.1 0`
