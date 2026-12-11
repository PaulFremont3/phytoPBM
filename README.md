This repository contains all code and data needed to reproduce the figures and tables in the paper:

Frémont *et al.*, *Particle-based representation of phytoplankton modulates emergent coexistence and biogeography in a model ocean*. preprint: https://www.biorxiv.org/content/10.64898/2026.10.30.763182v2

python environment to generate trajectories: environment_parcels.yml  
python environment for post analyses: environment.yml

environmental forcings: Zenodo archive `https://doi.org/10.5281/zenodo.24789490`  
reference simulations outputs: Zenodo archive `https://doi.org/10.5281/zenodo.19672455`

## Download
`git clone https://github.com/PaulFremont3/phytoPBM/`

## Tutorial
Either replicate the full study (part 1., ~7 days total) OR reproduce figures for the reference simulation (part 2) of the PBM and Eulerian model (chosen to be Vref=1L) (1 to 2 hours)

### 1. Full study
Follow the `README.md` files of each folder in the following order:
#### 1.1. `generate_Trajectories/`: this will generate the velocity, radiation, sunshine duration, eddies nutrient fields as well as trajectories files for the IBM  
#### 1.2. `precalculate_indexes/`: this will pre-calculate grid key for each trajectories (for faster computation of the IBM)  
#### 1.3. `variables_extraction/`: this will generate MLD, nutrient and temperature fields (can also be downloaded on Zenodo: 10.5281/zenodo.24789490)
#### 1.4. `Trajectories/`: trajectories will be stored there and there is one step to merge `.nc` files to concatenate them (for faster computation for high particle number simulations)  
#### 1.5. `simulations_PBM/` point 1.1 to 3.1: simulations of the IBM and post analysis  
#### 1.6. `simulations_Euler/` point 1.1 to 2.1: simulations of the Euler model and post analysis  
#### 1.7. Model comparison: point 4.1 to 6.1 of `simulations_PBM/`, then points 3.1 and 4.1 of `simulations_Euler/` finally point 7.1 and 8.1 of `simulations_PBM/`

### 2. Reference simulation
#### 2.1. download output data from the reference simulations (10.5281/zenodo.19672455) and forcing variables (10.5281/zenodo.24789490)  
#### 2.2. `simulations_PBM/` point 1.2 to 8.2: reference simulation of the IBM and post analysis
#### 2.3. `simulations_Euler/` point 1.2 to 5.2: reference simulation of the Euler model and post analysis
