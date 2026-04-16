This directory allows to extract MLD, temperature and nutrient (NO3) data to our custom grid.

## 1. Interpolate MLD data to the custom grid (mld data file is provided)
run `sbatch run_MLD_extraction.sbatch`  
Outputs: `MLD_na_*day*.txt`

## 2. Extract woa data from the website
- temperature: run `./extract_woa.sh /woa/WOA18/DATA/temperature/netcdf/A5B7/1.00/woa18_A5B7_t`
- nitrate run `./extract_woa.sh /woa/WOA18/DATA/nitrate/netcdf/all/1.00/woa18_all_n`

## 3. Interpolate nitrate and temperature data to custom grid
- temperature `sbatch run_variables_extraction.sh t A5B7 Temp Temp_field_na2_woa18_ 2`
- nitrate `sbatch run_variables_extraction.sh n all no3 Nut_field_na2_woa18_ 2`
