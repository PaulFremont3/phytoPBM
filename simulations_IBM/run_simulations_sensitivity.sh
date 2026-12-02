#!/bin/bash

sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 2500000.0 1 5 1.0 0.45 1 1.0 1 0.01 0 0
sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 2500000.0 1 5 1.0 0.45 1 1.0 1 0.1 181 0

sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 2750000.0 1 5 1.0 0.45 10 1.0 1 0.01 0 0
sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 2750000.0 1 5 1.0 0.45 10 1.0 1 0.1 181 0

sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 3000000.0 1 5 1.0 0.45 100 1.0 1 0.01 0 0
sbatch run_double_gyre_ecological_model_north_atlantic_par.sbatch 5 _na_eddies_K1000 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max2_min-005 1 1 1 100 3000000.0 1 5 1.0 0.45 100 1.0 1 0.1 181 0
