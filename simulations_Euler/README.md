This directory is to run and post process Euler model simulations (post analysis steps after 3. should be performed after running IBM simulations and post analysis up to point 4 in `simulations_IBM/`)

c++ dependencies: gcc/11.3.0, netcdf-cxx/gcc/11.3.0/, openmpi/gcc/11.3.0/zen2/, fstream, vector, cstdlib, iostream, map, algorithm, iterator, cstring, string, set, omp.h, cmath, netcdf, chrono, iostream, sstream, mpi.h, robin_hood.h

## 1. Compile the c++ main code
run `make`  (Makefile is provided)
Note: .exe is already provided so you can skip this step

## 2. run simulations
- create necessary directories for outputs: `mkdir biomass/  chl_matrices/  follow_B/  follow_Z/  im_seq/ richness_im/  shannon/  sigma/  species_matrices/  zoop_matrices/`
- run simulations: `./run_simulations_euler.sh`: longest simulations runs for around 5 days
- Outputs: .txt files above directories and others in the main folder

## 3. run post analysis: time series
- run `./run_post_an_euler.sh`
- Outputs:
  - pdfs of time series: `global_concentrations*pdf`
  - pdfs of trade offs: `*trade_off*pdf`

## 4. run post analysis: maps
-  run `./run_post_an_images_euler.sh`
-  Outputs:
  - `.png` in above created directories
  - mean images (yearly averages): `*variable*_mean_*pdf`, for variable in biomass, CHL, im_mean (dominant species), richness, shannon, sigma

## 5. create gifs
- run `./run_gifs_euler.sh`
- Output: gifs: `*variable*_*.gif` for variable in biomass, dominant_species, richness, shannon
