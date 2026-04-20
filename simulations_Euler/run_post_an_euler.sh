#!/bin/bash

sbatch run_Ecological_model_post_analysis_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 9.8 1 0 9
sbatch run_Ecological_model_post_analysis_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 9.8 10 0 9
sbatch run_Ecological_model_post_analysis_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 9.8 100 0 9

