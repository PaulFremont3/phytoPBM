This directory allows to interpolate MLD, temperature and nutrient (NO3) data to our custom grid and across the year.

R dependencies: matlabl, SDMTools, parallel, ncdf4, ncdf4.helpers, fields, raster, zoo

Note: some directories might have to be created (`mkdir`)

Outputs from this directory, necessary to run simulations, are made available from the Zenodo archive `https://doi.org/10.5281/zenodo.24789490`

## 1. Interpolate MLD data to the custom grid (mld data file is provided)
run `sbatch run_MLD_extraction.sbatch`  
Outputs: `MLD_na_*day*.txt`

## 2. Extract woa data from the website
- temperature: run `./extract_woa.sh /woa/WOA18/DATA/temperature/netcdf/A5B7/1.00/woa18_A5B7_t`
- nitrate run `./extract_woa.sh /woa/WOA18/DATA/nitrate/netcdf/all/1.00/woa18_all_n`

## 3. Interpolate nitrate and temperature data to custom grid
- temperature `sbatch run_variables_extraction.sh t A5B7 Temp Temp_field_na2_woa18_ 2`
- nitrate `sbatch run_variables_extraction.sh n all no3 Nut_field_na2_woa18_ 2`
- move the files to their respective directories: `mv Temp_field_na2_woa18_*txt ../Temperature/Temp_field_na2_woa18/` and `mv Nut_field_na2_woa18_ ../Nutrients/Nutrients_na2_woa18/`

## 4. Add eddies nutrient to the main nutrient field
- run `sbatch run_add_eddies_nutrients.sbatch na2 max2_min-005 na2`
- move the files to their directory: `mv Nut_field_log_phi_na_eddies_alone_max2_min-005*txt ../Nutrients/Nutrients_na_eddies_alone_max2_min-005/`
