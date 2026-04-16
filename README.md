This repository contains all code and data needed to reproduce the figures and tables in the paper:

Frémont *et al.*, *Discrete biomass representation modulates emergent coexistence and biogeographical structure in a spatial phytoplankton community individual-based model*.

### Download
`git clone https://github.com/PaulFremont3/phytoIBM/`

### Tutorial
Follow the `README.md` files of each folder in the following order:
1. `generate_Trajectories/`: this will generate the velocity, radiation, sunshine duration, eddies nutrient fields as well as trajectories files for the IBM  
2. `precalculate_indexes/`: this will pre-calculate grid key for each trajectories (for faster computation of the IBM)
3. `variables_extraction/`: this will generate MLD, nutrient and temperature fields
4. `Trajectories/`: trajectories will be stored there and there is one step to merge `.nc` files to concatenate them (for faster computation for high particle number simulations)
5. `simulations_IBM/` point 1 to 3: simulations of the IBM and post analysis
6. `simulations_Euler/` point 1 to 3: simulations of the Euler model and post analysis
7. Model comparison: point 4 to 6 of `simulations_IBM/`, then points 4 and 5 of `simulations_Euler/` and finally point 7 of `simulations_IBM/`
