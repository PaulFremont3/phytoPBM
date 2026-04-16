from argparse import ArgumentParser
import numpy as np
import math
import pytest
from datetime import timedelta as delta
from os import path
from random import randint, choices
import unittest
from netCDF4 import Dataset
from matplotlib import pyplot
import ppft
from operator import attrgetter
from random import randint, choices, uniform, choice
import time
from math import floor
import matplotlib.pyplot as plt
import sys
import xarray as xr
import os
from glob import glob
import os 

if __name__=="__main__":
  print('ok0')
  field=str(sys.argv[1])
  n_years=float(sys.argv[2])
  n_years0=int(n_years)
  n_part0=str(sys.argv[3])
  if len(n_part0)==2:
      n_part=int(n_part0[0])*1000000
  elif len(n_part0)==3:
      n_part=int(n_part0[0:2])*1000000
  Kh=str(sys.argv[4])
  setx=str(sys.argv[5])
  seed_val=int(sys.argv[6])
  print('ok')
  #start=int(sys.argv[7])

  field0=field+'K'+str(Kh)
  n_years=0.01
  ndays=round(365*n_years)
  print(ndays)
  #start = time.time()
  fname='traj_zarr/double_gyre'+field0+'_latlon_'+setx+'_'+str(n_years)+'_'+n_part0+'.zarr'
  print(fname)
  #files = glob(path.join(fname, "proc*"))
  #M1_out = xr.concat([xr.open_zarr(f) for f in files], dim='trajectory', compat='no_conflicts', coords='minimal')
  M1_out =xr.open_zarr(fname)
  #end=time.time()
  #print(end - start)
  #M1_out.lat.load().to_netcdf('traj_nc/double_gyre'+field0+'_lat_'+setx+'_'+str(n_years)+'_'+n_part0+'.nc')
  #M1_out.lon.load().to_netcdf('traj_nc/double_gyre'+field0+'_lon_'+setx+'_'+str(n_years)+'_'+n_part0+'.nc')
  for t in range(ndays):
    lts = M1_out.lat.isel(obs=t).load()
    los = M1_out.lon.isel(obs=t).load()
    # Add obs coordinate as a scalar coordinate (the time index)
    #lts = lts.expand_dims(obs=[t])
    #los = los.expand_dims(obs=[t])
    
    # Wrap in dataset with explicit naming and coords
    trajectory = np.arange(len(lts))

    # Clean dataset with clear dims
    lts_ds = xr.Dataset(
        data_vars={"lat": (["trajectory"], lts.values)},
        coords={"trajectory": trajectory},
    )

    los_ds = xr.Dataset(
        data_vars={"lon": (["trajectory"], los.values)},
        coords={"trajectory": trajectory},
    )

    print(f"Time step {t}: lat shape {lts.shape}, lon shape {los.shape}")
    print(f"lat data sample:\n{lts.values.flatten()[:5]}")
    print(f"lon data sample:\n{los.values.flatten()[:5]}")

    #lts_ds = lts.to_dataset()
    #los_ds = los.to_dataset()
    lts_ds.to_netcdf(
        f"traj_nc/double_gyre{field0}_lat_{setx}_{n_years}_{n_part0}_{t}.nc",
        engine="netcdf4",
        mode="w"
    )

    los_ds.to_netcdf(
        f"traj_nc/double_gyre{field0}_lon_{setx}_{n_years}_{n_part0}_{t}.nc",
        engine="netcdf4",
        mode="w"
    )
    #lts_ds.to_netcdf('traj_nc/double_gyre'+field0+'_lat_'+setx+'_'+str(n_years)+'_'+n_part0+'_'+str(t)+'.nc')
    #los_ds.to_netcdf('traj_nc/double_gyre'+field0+'_lon_'+setx+'_'+str(n_years)+'_'+n_part0+'_'+str(t)+'.nc')
    
    lts_ds.close()
    los_ds.close()

    os.sync()  # flush file system buffers
    print(t)
  #for t in range(n_years0):
  #  lts=M1_out.lat[dict(obs=[i for i in range(365*t, 365*t+365)])]
  #  los=M1_out.lon[dict(obs=[i for i in range(365*t, 365*t+365)])]
  #  lts.to_netcdf('traj_nc/double_gyre'+field0+'_lat_'+setx+'_'+str(n_years)+'_'+n_part0+'_year'+str(t)+'.nc')
  #  los.to_netcdf('traj_nc/double_gyre'+field0+'_lon_'+setx+'_'+str(n_years)+'_'+n_part0+'_year'+str(t)+'.nc')
