#!/bin/bash
date=$1
k="1000"
vrefs="1 10 100"
for v in $vrefs:
do
	vref="$( echo $v | tr -d ":" )";
	sbatch run_double_gyre_ecological_model_north_atlantic_euler.sbatch 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 $vref 0 0.01 0;
	echo 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 1 1 1 100 0 10 1 5 1.0 0.45 $vref 0 0.01 0 >> simulations_sensitivity_euler_${date}.txt;

	sbatch run_double_gyre_ecological_model_north_atlantic_euler.sbatch 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 $vref 0 0.1 181;
        echo 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 1 1 1 100 0 10 1 5 1.0 0.45 $vref 0 0.1 181 >> simulations_sensitivity_euler_${date}.txt;
	#sbatch run_double_gyre_ecological_model_north_atlantic_euler.sbatch 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 $vref 1 0.01 0;
        #echo 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 1 1 1 100 0 10 1 5 1.0 0.45 $vref 1 0.01 0 >> simulations_sensitivity_euler_${date}.txt;

        #sbatch run_double_gyre_ecological_model_north_atlantic_euler.sbatch 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 _na2_woa18 1 1 1 100 0 10 1 5 1.0 0.45 $vref 1 0.1 181;
        #echo 5 _woa18 _na_eddies_K$k _log_phi_na2_eddies_max2_min-005 1 1 1 100 0 10 1 5 1.0 0.45 $vref 1 0.1 181 >> simulations_sensitivity_euler_${date}.txt;
done

# $1 seed;
# $2 seasonality;
# $3 velocity field;
# $4 nutrients field;
# $5 temperature field;
# $6 light (0 or 1);
# $7 self shading (0 or 1);
# $8 transport (0 or 1);
# $9 number species per groups (I use 100);
# $10 initial biomass of a particle (determines the number of particles and when they divide):m0 minimun of 200000000.0 with transport, 5000000.0 for no transport; not relevant for euler put 0
# $11 number of years;
# $12 0:carrying capacity=N or 1:carrying capacity corrected ;
# $13 Grazing type;0= no grazing, 1=phytoplankton approximation; 2=generalist grazer lokta volterra; 4=generalist grazer holling type I; 5=generalist grazer holling type II;
# $14 grazing rate
# $15 dz2
# $16 volume reference
# $17 transport integration type 0: with bio, 1: 24 step every day after bio
# $18 init
# $19 offset start
