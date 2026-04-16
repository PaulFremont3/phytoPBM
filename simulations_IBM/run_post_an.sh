#!/bin/bash
date=$1
k="1000"
vrefs="1 10"
mos="50000000 25000000 10000000 5000000 1000000 500000 250000 170000"
for v in $vrefs:
do
	vref="$( echo $v | tr -d ":" )";
	for u in $mos:
	do
	m="$( echo $u | tr -d ":" )";
	echo $vref;
	echo $m;
  	sbatch run_Ecological_model_post_analysis.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 $m 10 1 5 9.8 $vref 1.0 9;
	done
done

mos="50000000 25000000 10000000 5000000 1000000 500000 200000"
vref="100"
for u in $mos:
do
        m="$( echo $u | tr -d ":" )";
        echo $vref;
        echo $m;
        sbatch run_Ecological_model_post_analysis.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 $m 10 1 5 9.8 $vref 1.0 9;
done



#for v in $vrefs:
#do
#	vref="$( echo $v | tr -d ":" )";
#	sbatch run_Ecological_model_post_analysis.sbatch 5 _woa18 _na_eddies_K${k} _log_phi_na2_eddies_max08 _na2_woa18 1 1 0 100 9000000 10 1 0 1 $vref 5.0 9;
	#echo 5 _na_eddies_K${k} 10 _woa18 2M _na2_woa18 _log_phi_na2_eddies_max08 1 1 0 100 9000000.0 1 0 1 $vref 5.0 >> simulations_${date}.txt
#done
