#!/bin/bash
sbatch run_make_gif_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 1 0 9 10 3.04 0 0
sbatch run_make_gif_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 10 0 9 10 3.04 0 0
sbatch run_make_gif_euler.sbatch 5 _woa18 _na_eddies_K1000 _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 100 0 9 10 3.04 0 0
