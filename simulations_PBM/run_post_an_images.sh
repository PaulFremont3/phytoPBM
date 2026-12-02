#!/bin/bash
date=$1
k="1000"
vref="1"
mos="2500000 8000000 25000000 80000000 250000000"
for u in $mos:
	do
	m="$( echo $u | tr -d ":" )";
	echo $vref;
	echo $m;
  	sbatch run_Ecological_model_post_analysis_images_dask.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 $m 10 1 5 1.0 0.45 $vref 1.0 9 0.1 0 78913 87600 1 0 3;
done



vref="10"
mos="2750000 8500000 27500000 85000000 275000000"
for u in $mos:
        do
        m="$( echo $u | tr -d ":" )";
        echo $vref;
        echo $m;
        sbatch run_Ecological_model_post_analysis_images_dask.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 $m 10 1 5 1.0 0.45 $vref 1.0 9 0.1 0 78913 87600 1 0 3;
done



mos="2600000 3000000 9500000 30000000 95000000 300000000"
vref="100"
for u in $mos:
        do
        m="$( echo $u | tr -d ":" )";
        echo $vref;
        echo $m;
        sbatch run_Ecological_model_post_analysis_images_dask.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 $m 10 1 5 1.0 0.45 $vref 1.0 9 0.1 0 78913 87600 1 0 3;
done


