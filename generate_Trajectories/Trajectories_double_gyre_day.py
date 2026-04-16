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
fieldset.add_constant_field("Kh_zonal", Kh, mesh="flat")
fieldset.add_constant_field("Kh_meridional", Kh, mesh="flat")
fieldset.add_constant('dres', 4000)

def BounceParticle(particle, fieldset, time):
    if particle.lon < fieldset.minlon:
        particle.lon = 2 * fieldset.minlon - particle.lon
    elif particle.lon > fieldset.maxlon:
        particle.lon = 2 * fieldset.maxlon - particle.lon

    if particle.lat < fieldset.minlat:
        particle.lat = 2 * fieldset.minlat - particle.lat
    elif particle.lat > fieldset.maxlat:
        particle.lat = 2 * fieldset.maxlat - particle.lat

#def BounceParticle(particle, fieldset, time):
#    if particle_dlon < fieldset.minlon:
#        particle_dlon += 2 * fieldset.minlon - particle_dlon - particle_dlon # second - particle_dlon is to set to 0 the original particle_dlon
#    elif particle_dlon > fieldset.maxlon:
#        particle_dlon += 2 * fieldset.maxlon - particle_dlon - particle_dlon
##
#    if particle_dlat < fieldset.minlat:
#        particle_dlat += 2 * fieldset.minlat - particle_dlat - particle_dlat
#    elif particle_dlat > fieldset.maxlat:
#        particle_dlat += 2 * fieldset.maxlat - particle_dlat - particle_dlat


def DeleteParticle(particle, fieldset, time):
    print(particle.lon)
    print(particle.lat)
    print(' ')
    particle.delete()
    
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
init_lon=[random.uniform(0, mxlon+dx/2) for i in range(n_part)]
init_lat=[random.uniform(0, mxlat+dy/2) for i in range(n_part)]
pset = ParticleSet.from_list(fieldset=fieldset,   # the fields on which the particles are advected
                             pclass=JITParticle,  # the type of particles (JITParticle or ScipyParticle)
                             lon=init_lon, # a vector of release longitudes
                             lat=init_lat)
kernels= pset.Kernel(AdvectionDiffusionEM) +pset.Kernel(BounceParticle) # pset.Kernel(BrownianMotion2D)+
n_years=float(sys.argv[2])
setx=str(sys.argv[5])
traj_dict={'lat':init_lat, 'lon':init_lon}

field0=field+'K'+str(Kh)
#n_years0 = int(n_years)

dt=86400
ParcelsRandom.seed(1)
#n_years=0.01
ndays=round(365*n_years)
print(ndays)
#output_name = pset.ParticleFile(name='double_gyre'+field0+'_latlon_'+setx+'.zarr',
#                                     chunks=(len(pset), 1),outputdt=delta(seconds=dt))
start0 = time.time()


job_id = os.environ.get("SLURM_JOB_ID")

fname='/tmp/traj_zarr/' +job_id+'/double_gyre'+field0+'_latlon_'+setx+'_'+str(n_years)+'_'+n_part0+'.zarr'
output_name = pset.ParticleFile(name=fname, chunks=(len(pset), 1),outputdt=delta(seconds=dt))

#pset.execute(kernels,
#             runtime=delta(days=ndays),
#             dt=delta(hours=1),
#             output_file=output_name,
#             verbose_progress=True)
for t in range(ndays):
    start = time.time()
    
    #fname='traj_zarr/double_gyre'+field0+'_latlon_'+setx+'_'+str(n_years)+'_'+n_part0+'_'+str(t)+ '.zarr'
    #output_name = pset.ParticleFile(name=fname,
    #                                 chunks=(len(pset), 1),outputdt=delta(seconds=dt))
    
    
    pset.execute(kernels,runtime=delta(seconds=dt),
                dt=delta(hours=1),
                output_file=output_name,
                verbose_progress=True)
                #output_file=output_name,verbose_progress=True)
                #recovery={ErrorCode.ErrorOutOfBounds: DeleteParticle})
    
    #current_time = pset.time if isinstance(pset.time, (float, int)) else pset.time[0]
     # Extract latitudes after one day of simulation
    #lats = [p.lat for p in pset]  # Only active particles (optional)
    
    # Save to text file
    #with open(f"/tmp/latitudes_day{t}.txt", "w") as f:
    #    for lat in lats:
    #        f.write(f"{lat:.6f}\n")

    os.system("sync")
    #start_size = os.path.getsize(fname) if os.path.exists(fname) else 0
    #print(start_size)
    #end_size=1
    #i=0
    #while start_size!=end_size:
    #    start_size = os.path.getsize(fname) if os.path.exists(fname) else 0
    #    output_name.write(pset, time=current_time)
    #    time.sleep(0.1)
    #    end_size=os.path.getsize(fname) if os.path.exists(fname) else 0
    #    print('end size')
    #    print(end_size)
    #    i+=1
    #print(i)
    #output_name.write(pset)
    #output_name.sync()          # flush buffer to disk immediately
    print(t)
    end=time.time()
    #output_name.close()
    
    
    #M1_out = xr.open_zarr('double_gyre'+field0+'_latlon_'+setx+'_'+str(t)+ '.zarr')
    #files = glob(path.join(fname, "proc*"))
    #M1_out = xr.concat([xr.open_zarr(f) for f in files], dim='trajectory', compat='no_conflicts', coords='minimal')
    #end = time.time()
    #print(end - start)
    #start = time.time()
    #M1_out.lat.load().to_netcdf('double_gyre'+field0+'_lat_'+setx+'_'+str(n_years)+'_'+str(t)+'.nc')
    #M1_out.lon.load().to_netcdf('double_gyre'+field0+'_lon_'+setx+'_'+str(n_years)+'_'+str(t)+'.nc')
    #end=time.time()
    
    
    print(end - start)


# Target directory where you want to move the .zarr file
target_dir = "/home/pfremont/scratch/model_double_gyre/generate_Trajectories/traj_zarr"
os.makedirs(target_dir, exist_ok=True)  # Make sure the target directory exists

# Move the file
shutil.move(fname, os.path.join(target_dir, os.path.basename(fname)))

end0=time.time()
print(end0 - start0)

# Explicitly flush and close after the loop
#output_name.close()

#start = time.time()
#fname='traj_zarr/double_gyre'+field0+'_latlon_'+setx+'_'+str(n_years)+'_'+n_part0+'.zarr'
#files = glob(path.join(fname, "proc*"))
#M1_out = xr.concat([xr.open_zarr(f) for f in files], dim='trajectory', compat='no_conflicts', coords='minimal')
#end=time.time()
#print(end - start)

#for t in range(ndays):
    #start = time.time()
#    lts=M1_out.lat[dict(obs=t)]
#    los=M1_out.lon[dict(obs=t)]
#    lts.to_netcdf('traj_nc/double_gyre'+field0+'_lat_'+setx+'_'+str(n_years)+'_'+n_part0+'_'+str(t)+'.nc')
#    los.to_netcdf('traj_nc/double_gyre'+field0+'_lon_'+setx+'_'+str(n_years)+'_'+n_part0+'_'+str(t)+'.nc')
