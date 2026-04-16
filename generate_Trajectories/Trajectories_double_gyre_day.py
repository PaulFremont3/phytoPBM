from parcels import FieldSet, ParticleSet, ScipyParticle,AdvectionDiffusionM1, JITParticle,Field, grid, tools#, plotTrajectoriesFile, ErrorCode
from parcels import AdvectionRK4, AdvectionDiffusionEM,Variable
import parcels.rng as ParcelsRandom
from argparse import ArgumentParser
import numpy as np
import math
import pytest
from datetime import timedelta as delta
from os import path
import unittest
from netCDF4 import Dataset
import ppft
from operator import attrgetter
from random import randint, choices, uniform, choice
import time
from math import floor
import random
import matplotlib.pyplot as plt
import pickle
import sys
import xarray as xr
import os
from glob import glob
import shutil

seed_val=int(sys.argv[6]) # equal to the number of the set
random.seed(seed_val)


def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
Kh=str(sys.argv[4])
field=str(sys.argv[1])
if field == '0':
    field = ''
filename='double_gyre'+field
fieldset = FieldSet.from_parcels(filename, time_periodic=86400*365)
fieldset.add_constant_field("Kh_zonal", Kh, mesh="flat") # zonal diffusion constant
fieldset.add_constant_field("Kh_meridional", Kh, mesh="flat") # meridional diffusion constant
fieldset.add_constant('dres', 4000) # to avoid off limits particles

# bounce particle kernel (boundary condition)
def BounceParticle(particle, fieldset, time):
    if particle.lon < fieldset.minlon:
        particle.lon = 2 * fieldset.minlon - particle.lon
    elif particle.lon > fieldset.maxlon:
        particle.lon = 2 * fieldset.maxlon - particle.lon

    if particle.lat < fieldset.minlat:
        particle.lat = 2 * fieldset.minlat - particle.lat
    elif particle.lat > fieldset.maxlat:
        particle.lat = 2 * fieldset.maxlat - particle.lat



def DeleteParticle(particle, fieldset, time):
    print(particle.lon)
    print(particle.lat)
    print(' ')
    particle.delete()

# dimensions of double gyre
slon=125
slat=145
size_x=5.e6
size_y=5.8*1.e6
dy = size_x/(slon)
dx= size_y/(slat)
print(dx)
lon = np.linspace(dx/2, 5.e6-dx/2,slon, dtype=np.float64)
lat = np.linspace(dy/2, 5.8*1.e6-dy/2, slat, dtype=np.float64)

# Bouncing boundaries
fieldset.add_constant('maxlat', max(lat)+dy/2 )
fieldset.add_constant('minlat', 0)
fieldset.add_constant('maxlon', max(lon)+dx/2 )
fieldset.add_constant('minlon', 0)


n_part0=str(sys.argv[3])
if len(n_part0)==2:
    n_part=int(n_part0[0])*1000000
elif len(n_part0)==3:
    n_part=int(n_part0[0:2])*1000000
print(n_part)
mxlon = np.max(lon)
mxlat = np.max(lat)

# initialization of particles positions
init_lon=[random.uniform(0, mxlon+dx/2) for i in range(n_part)]
init_lat=[random.uniform(0, mxlat+dy/2) for i in range(n_part)]
pset = ParticleSet.from_list(fieldset=fieldset,   # the fields on which the particles are advected
                             pclass=JITParticle,  # the type of particles (JITParticle or ScipyParticle)
                             lon=init_lon, # a vector of release longitudes
                             lat=init_lat)
# kerbels for parcels
kernels= pset.Kernel(AdvectionDiffusionEM) +pset.Kernel(BounceParticle) 
n_years=float(sys.argv[2])
setx=str(sys.argv[5])
traj_dict={'lat':init_lat, 'lon':init_lon}

field0=field+'K'+str(Kh)

dt=86400
ParcelsRandom.seed(1)
ndays=round(365*n_years)
print(ndays)

start0 = time.time()
fname='traj_zarr/double_gyre'+field0+'_latlon_'+setx+'_'+str(n_years)+'_'+n_part0+'.zarr'
output_name = pset.ParticleFile(name=fname, chunks=(len(pset), 1),outputdt=delta(seconds=dt))

for t in range(ndays):
    start = time.time()
    pset.execute(kernels,runtime=delta(seconds=dt),
                dt=delta(hours=1),
                output_file=output_name,
                verbose_progress=True)

    os.system("sync")
    print(t)
    end=time.time()
    print(end - start)

# Target directory where you want to move the .zarr file
target_dir = "/home/pfremont/scratch/model_double_gyre/generate_Trajectories/traj_zarr"
os.makedirs(target_dir, exist_ok=True)  # Make sure the target directory exists

# Move the file
shutil.move(fname, os.path.join(target_dir, os.path.basename(fname)))

end0=time.time()
print(end0 - start0)
