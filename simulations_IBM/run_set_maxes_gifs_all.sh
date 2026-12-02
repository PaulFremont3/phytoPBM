#!/bin/bash

names="biomass zoop chl sigma shannon chl-to-c"

for n in $names;
do
	sbatch run_set_maxes_gifs.sbatch $n 5 ../simulations_euler_3/ 78913 87600
done
