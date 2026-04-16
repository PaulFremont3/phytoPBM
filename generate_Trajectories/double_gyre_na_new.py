from parcels import FieldSet, ParticleSet, ScipyParticle, JITParticle,  Field, grid, tools
from parcels import AdvectionRK4, Variable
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
import random
import matplotlib.pyplot as plt
from netCDF4 import Dataset
import pickle
import seaborn as sns

def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

umax=0.15
umax0=0.15
#pi=3.14159265
wx=1/5.e6
wy=1/(5.8*1.e6)*2
w_0 = 1/(250.e3)
#lon = np.linspace(0, 5.e6,20, dtype=np.float32)
#lat = np.linspace(0, 10.e6, 40, dtype=np.float32)
#A=25.e-8
pi=3.14159265

wt=2*pi/(365*86400.)
wt0 = wt*365/4
wt1 = wt*365/(30*2)
A=umax/(pi*wx)
A_0 = umax0/(pi*w_0)
#At=A_0*w_0/wt
e=0.25*wx
slon=125
slat=145
size_x=5.e6
size_y=5.8*1.e6
dx = size_x/(slon)
dy= size_y/(slat)
div=2
lon = np.linspace(dx/2, 5.e6-dx/2,slon, dtype=np.float32)
lat = np.linspace(dy/2, 5.8*1.e6-dy/2, slat, dtype=np.float32)
#lon = np.linspace(0, 5.e6,slon, dtype=np.float32)
#lat = np.linspace(0, 5.8*1.e6, slat, dtype=np.float32)
lon0 = np.linspace(dx/2, 5.e6-dx/2,int(slon/div), dtype=np.float32)
lat0 = np.linspace(dy/2, 5.8*1.e6-dy/2, int(slat/div), dtype=np.float32)

time_sim = np.linspace(0, 364*86400, 365, dtype=np.float32)
#dx =  lon[1] - lon[0]
#dy =  lat[1] - lat[0]
[x, y] = np.mgrid[:lon.size, :lat.size]

dx0 = lon0[1] - lon0[0]
dy0 =  lat0[1] - lat0[0]
[x0, y0] = np.mgrid[:lon0.size, :lat0.size]
  
# Define arrays U (zonal), V (meridional), and P (sea surface height) on A-grid
U = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
V = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
U0 = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
V0 = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)

u = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
v = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
#u_b = np.zeros((lon0.size+2,lat0.size+2,365), dtype=np.float32)
#v_b = np.zeros((lon0.size+2,lat0.size+2,365), dtype=np.float32)

#U_b = np.zeros((lon0.size+2,lat0.size+2,365), dtype=np.float32)
#V_b = np.zeros((lon0.size+2,lat0.size+2,365), dtype=np.float32)


stream=1+0.3*np.sin(2*wx*pi*x*dx)
rmsu = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)

# Nutrients proportionnels à phi + seasonality + log
Nut = np.zeros((lon.size+2,lat.size+2), dtype=np.float32)
Nut1 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

# Linear nutrient gradient
Nut2 = np.zeros((lon.size+2,lat.size+2), dtype=np.float32)
Nut3 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

# logLinear nutrient gradient 
Nut4 = np.zeros((lon.size+2,lat.size+2), dtype=np.float32)
Nut5 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

# Nutrients proportionnels à phi + nouvelle saisonnalité (nord uniquement) + log
north_mat = np.zeros((lon.size,lat.size), dtype=np.float32)
north_mat[:,int((lat.size-1)/2):lat.size]=1
south_mat = np.zeros((lon.size,lat.size), dtype=np.float32)
south_mat[:,0:int((lat.size-1)/2)]=1
Nut6 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
Nut6_1 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
Nut6_2 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

Temp = np.zeros((lon.size+2,lat.size+2), dtype=np.float32)
Temp1 = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

Temp_s = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
# Gradients of temparature found in the north atlantic
Temp_north = np.concatenate((np.linspace(4.1, 4.9, 91) , np.linspace(4.9, 7.8, 91),np.linspace(7.8, 5.1, 91), np.linspace(5.1, 4.1, 93)))
Temp_south = np.concatenate((np.linspace(24.5, 25.2, 91), np.linspace(25.2, 27.5, 91), np.linspace(27.5, 27.1, 91), np.linspace(27.1, 24.5, 93)))
Temp_north = np.roll(Temp_north, 45) # shift to have minimum tempearure at mid winter (15th february) 
Temp_south = np.roll(Temp_south, 45) # shift to have minimum tempearure at mid winter (15th february)

# seasonal solar irradiation and SSD (day length)
Rad = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
SSD = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)

dt=2*pi/wt/365

minnut=0.02
maxnut=2
a=(maxnut-minnut)/((slat-1)*dy)
b=minnut
b1=np.log(minnut)
a1=(np.log(maxnut)-b1)/((slat-1)*dy)

max_temp = 26
min_temp = 6
at=(max_temp-min_temp)/((slat-1)*dy)
bt=min_temp

#solar constant
Isc=1367
#variation of the solar constant with period of the year
I0=[0.7*Isc*(1+0.034*np.cos(2*pi*(t%365+1)/365)) for t in range(1, 366)]
#days of the year expressed as an angle
phis =[360*(t%365)*pi/(365*180) for t in range(1, 366)]
#solar declination
delta= [0.39637-22.9133*np.cos(phi)+4.02543*np.sin(phi)-0.3872*np.cos(2*phi)+0.052*np.sin(2*phi) for phi in phis]
# latitude in degrees
lat_deg=(y*dy/1000+110*12.5)/110
# solar zenith elevation
alpha=np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
for t in range(365): 
    j=90-np.arcsin(np.sin(delta[t]*pi/180)*np.sin(lat_deg*pi/180)+np.cos(lat_deg*pi/180)*np.cos(delta[t]*pi/180))*180/pi
    #j[j>90]=90
    alpha[1:(slon+1),1:(slat+1),t]=j
f_par=0.43#fraction of solar radiation of wavelength between 400 and 700 nm
alb=0.04#albedo of sea surface
W=6#cloud fraction in oktas

acs=[]

#shift to have maximum nutrients at day 45 (february 15th)
shift=45
for t in range(365):                              
    
    U[1:(slon+1),1:(slat+1),t]=-A*pi*wx*np.sin(wx*pi*x*dx)*np.cos(wy*pi*y*dy)
                                      
    V[1:(slon+1),1:(slat+1),t]= A*pi*wx*np.cos(wx*pi*x*dx)*np.sin(wy*pi*y*dy)
    
    #U_b[1:(slon0+1),1:(slat0+1),t]=-A*pi*wx*np.sin(wx*pi*x0*dx0)*np.cos(wy*pi*y0*dy0)
    
    #V_b[1:(slon0+1),1:(slat0+1),t]= A*pi*wx*np.cos(wx*pi*x0*dx0)*np.sin(wy*pi*y0*dy0)

    U0[1:(slon+1),1:(slat+1),t]=-A*pi*wx*np.sin(wx*pi*x*dx)*np.cos(wy*pi*y*dy)*stream
                                      
    V0[1:(slon+1),1:(slat+1),t]= A*pi*wx*np.cos(wx*pi*x*dx)*np.sin(wy*pi*y*dy)*stream
    
    u[1:(slon+1),1:(slat+1),t]=(-A_0*pi*w_0*np.sin(w_0*pi*x*dx)*np.cos(w_0*pi*y*dy))*np.cos(wt1*t*dt)
                                      
    v[1:(slon+1),1:(slat+1),t]= (A_0*pi*w_0*np.cos(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt)

    #u_b[1:(slon0+1),1:(slat0+1),t]=(-A_0*pi*w_0*np.sin(w_0*pi*x0*dx0)*np.cos(w_0*pi*y0*dy0))*np.cos(wt1*t*dt)

    #v_b[1:(slon0+1),1:(slat0+1),t]= (A_0*pi*w_0*np.cos(w_0*pi*x0*dx0)*np.sin(w_0*pi*y0*dy0))*np.cos(wt1*t*dt)
                                              
    rmsu[1:(slon+1),1:(slat+1),t]=np.sqrt(U[1:(slon+1),1:(slat+1),t]**2+V[1:(slon+1),1:(slat+1),t]**2)
    Nut1[1:(slon+1),1:(slat+1),t]=-((A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy))*(2+np.sin(wt*t*dt))+(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt))
    
    Nut3[1:(slon+1),1:(slat+1),t]=a*(slat-1-y)*dy+b
    Nut5[1:(slon+1),1:(slat+1),t]=a1*(slat-1-y)*dy+b1
    
    Nut6[1:(slon+1),1:(slat+1),t]=-((A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy))*south_mat+(A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy))*(np.sin(wt*t*dt))*north_mat+(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt))    
    Nut6_1[1:(slon+1),1:(slat+1),t]=-((A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy))*south_mat+(A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy))*(np.sin(wt*(t+shift)*dt))*north_mat+(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt))
    Nut6_2[1:(slon+1),1:(slat+1),t]=-(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt)

   # Nut6_3[1:(slon+1),1:(slat+1),t]=(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt)*north_mat
   # Nut6_4[1:(slon+1),1:(slat+1),t]=(A_0*np.sin(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt)*south_mat

    Temp1[1:(slon+1),1:(slat+1),t]=at*(slat-1-y)*dy+bt

    max_temp_t = Temp_south[t]
    min_temp_t = Temp_north[t]
    at_t=(max_temp_t-min_temp_t)/((slat-1)*dy)
    bt_t=min_temp_t
    Temp_s[1:(slon+1),1:(slat+1),t]=at_t*(slat-1-y)*dy+bt_t
    
    #day length
    N= 0.133*np.arccos(-np.tan(lat_deg*pi/180)*np.tan(delta[t]*pi/180))*180/pi
    if (t<90 or t>90*3):
        N[np.isnan(N)]=0
    else:
        N[np.isnan(N)]=24
    cosine_effect=np.cos(alpha[1:(slon+1),1:(slat+1),t]*pi/180)
    ##Rad[1:(slon+1),1:(slat+1),t]=2*np.array(N)*3600*I0[t]*cosine_effect/pi
    Cfac=1-0.0775*W+0.0019*(90-alpha[1:(slon+1),1:(slat+1),t]) # effect of clouds on atmospheric transmission
    Rad[1:(slon+1),1:(slat+1),t]=I0[t]*cosine_effect*f_par*(1-alb)*Cfac
    SSD[1:(slon+1),1:(slat+1),t]=np.array(N)/24

#K=1000
data = {'U':U+u, 'V':V+v}# 'Kh_zonal': K*np.ones((lon.size+2,lat.size+2, 365)),
        #'Kh_meridional':  K*np.ones((lon.size+2,lat.size+2, 365))}
lon_halo = np.linspace(-dx/2, 5.e6+dx/2,slon+2, dtype=np.float32)
lat_halo = np.linspace(-dy/2, 5.8*1.e6+dy/2, slat+2, dtype=np.float32)
dimensions = {'lon': lon_halo, 'lat': lat_halo, 'time': time_sim}
fieldset=FieldSet.from_data(data, dimensions, transpose=True, mesh='flat')
filename='double_gyre_na_eddies_'
#fieldset.write(filename)

#data0 = {'U':U0+u, 'V':V0+v}
#dimensions = {'lon': lon, 'lat': lat, 'time': time_sim}
#fieldset=FieldSet.from_data(data0, dimensions, transpose=True, mesh='flat')
#filename='double_gyre_na_eddies_stream'
#fieldset.write(filename)
#print(u_b.shape)
#print(v_b.shape)
#data = {'U':u_b, 'V':v_b}
#dimensions = {'lon': lon0, 'lat': lat0, 'time': time_sim}
#fieldset=FieldSet.from_data(data, dimensions, transpose=True, mesh='flat')
#filename='double_gyre_na_eddies_only'
#fieldset.write(filename)

#data = {'U':U_b, 'V':V_b}
#dimensions = {'lon': lon0, 'lat': lat0, 'time': time_sim}
#fieldset=FieldSet.from_data(data, dimensions, transpose=True, mesh='flat')
#filename='double_gyre_na_'
#fieldset.write(filename)

Nut[1:(slon+1),1:(slat+1)]= A*np.sin(wx*pi*x*dx)*np.sin(wy*pi*y*dy)
Nut2[1:(slon+1),1:(slat+1)]=a*(slat-1-y)*dy+b
Nut4[1:(slon+1),1:(slat+1)]=a1*(slat-1-y)*dy+b1

Temp[1:(slon+1),1:(slat+1)] = at*(slat-1-y)*dy+bt

new_max1=np.log(maxnut)
new_min1=np.log(minnut)
Nut_scaled = (new_max1-new_min1)*(Nut1-np.max(Nut1))/(np.max(Nut1)-np.min(Nut1))+new_max1
Nut_scaled0 = (new_max1-new_min1)*(Nut6-np.max(Nut6))/(np.max(Nut6)-np.min(Nut6))+new_max1

maxnut0 = 4
new_max2 = np.log(maxnut0)
Nut_scaled1 = (new_max2-new_min1)*(Nut1-np.max(Nut1))/(np.max(Nut1)-np.min(Nut1))+new_max2
Nut_scaled2 = (new_max2-new_min1)*(Nut6-np.max(Nut6))/(np.max(Nut6)-np.min(Nut6))+new_max2

maxnut1 = 6
new_max3 = np.log(maxnut1)
Nut_scaled3 = (new_max3-new_min1)*(Nut1-np.max(Nut1))/(np.max(Nut1)-np.min(Nut1))+new_max3
Nut_scaled4 = (new_max3-new_min1)*(Nut6-np.max(Nut6))/(np.max(Nut6)-np.min(Nut6))+new_max3

maxnut2 = 10
maxnut3= 12.5
maxnut4 = 15
new_max4 = np.log(maxnut2)
new_max5 = np.log(maxnut3)
new_max6 = np.log(maxnut4)
Nut_scaled5 = (new_max4-new_min1)*(Nut6_1-np.max(Nut6_1))/(np.max(Nut6_1)-np.min(Nut6_1))+new_max4
Nut_scaled6 = (new_max5-new_min1)*(Nut6_1-np.max(Nut6_1))/(np.max(Nut6_1)-np.min(Nut6_1))+new_max5
Nut_scaled7 = (new_max6-new_min1)*(Nut6_1-np.max(Nut6_1))/(np.max(Nut6_1)-np.min(Nut6_1))+new_max6

Nut_scaled8 = (new_max6-new_min1)*(Nut6_2-np.max(Nut6_2))/(np.max(Nut6_2)-np.min(Nut6_2))+new_max6

new_max7=np.log(0.8)
new_min7=np.log(0.00004)
Nut_scaled9 = (new_max7-new_min7)*(Nut6_2-np.max(Nut6_2))/(np.max(Nut6_2)-np.min(Nut6_2))+new_max7


nut = np.exp(Nut_scaled)
nut0 = np.exp(Nut_scaled0)
nut1 = np.exp(Nut_scaled1)
nut2 = np.exp(Nut_scaled2)
nut3 = np.exp(Nut_scaled3)
nut4 = np.exp(Nut_scaled4)
nut5 = np.exp(Nut_scaled5)
nut6 = np.exp(Nut_scaled6)
nut7 = np.exp(Nut_scaled7)
nut8 = np.exp(Nut_scaled8)
nut9 = np.exp(Nut_scaled9)
def save_files(obj, name ):
  for t in range(365):
    with open(name+str(t)+'.txt', 'w') as f:
      for i in range(1,lon.size+1):
        for j in range(1,lat.size+1):
          f.write(str(obj[i,j,t]))
          f.write(' ')
    f.close()

new_max8=np.log(0.1)
new_min8=np.log(0.00004)
Nut_scaled10=(new_max8-new_min8)*(Nut6_2-np.max(Nut6_2))/(np.max(Nut6_2)-np.min(Nut6_2))+new_max8
nut10=np.exp(Nut_scaled10)

# positive eddies input north, negative south
new_max9=np.log(0.1)
new_min9=np.log(0.00004)
Nut_scaled11=np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
Nut_scaled11[:,int((slat+1)/2+1):(slat+2),:]=(new_max7-new_min7)*(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]-np.max(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]))/(np.max(Nut6_2[:,int((slat+1)/2+1):(slat+2),:])-np.min(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]))+new_max7
Nut_scaled11[:,0:int((slat+1)/2+1),:]=( (new_max9-new_min9)*(Nut6_2[:,0:int((slat+1)/2+1),:]-np.max(Nut6_2[:,0:int((slat+1)/2+1),:]))/(np.max(Nut6_2[:,0:int((slat+1)/2+1),:])-np.min(Nut6_2[:,0:int((slat+1)/2+1),:]))+new_max9)
nut11=np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
nut11[:,int((slat+1)/2+1):(slat+2),:]=np.exp(Nut_scaled11[:,int((slat+1)/2+1):(slat+2),:])
nut11[:,0:int((slat+1)/2+1),:]=-np.exp(Nut_scaled11[:,0:int((slat+1)/2+1),:])


new_max10=np.log(0.05)
new_min10=np.log(0.0000001)
new_max11=np.log(2)
new_min11=np.log(0.0000001)
Nut_scaled12=np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
Nut_scaled12[:,int((slat+1)/2+1):(slat+2),:]=(new_max11-new_min11)*(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]-np.max(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]))/(np.max(Nut6_2[:,int((slat+1)/2+1):(slat+2),:])-np.min(Nut6_2[:,int((slat+1)/2+1):(slat+2),:]))+new_max11
Nut_scaled12[:,0:int((slat+1)/2+1),:]=( (new_max10-new_min10)*(Nut6_2[:,0:int((slat+1)/2+1),:]-np.max(Nut6_2[:,0:int((slat+1)/2+1),:]))/(np.max(Nut6_2[:,0:int((slat+1)/2+1),:])-np.min(Nut6_2[:,0:int((slat+1)/2+1),:]))+new_max10)
nut12=np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
nut12[:,int((slat+1)/2+1):(slat+2),:]=np.exp(Nut_scaled12[:,int((slat+1)/2+1):(slat+2),:])
nut12[:,0:int((slat+1)/2+1),:]=-np.exp(Nut_scaled12[:,0:int((slat+1)/2+1),:])

#save_files(obj=nut0, name='Nut_field_log_phi_na_eddies_max2_season1year_')
#save_files(obj=nut2, name='Nut_field_log_phi_na_eddies_max4_season1year_')
#save_files(obj=nut4, name='Nut_field_log_phi_na_eddies_max6_season1year_')
#save_files(obj=nut5, name='Nut_field_log_phi_na_eddies_max10_season1year0_')
#save_files(obj=nut6, name='Nut_field_log_phi_na_eddies_max12_season1year0_')
#save_files(obj=nut7, name='Nut_field_log_phi_na_eddies_max15_season1year0_')
#save_files(obj=nut8, name='Nut_field_log_phi_na_eddies_alone_max15_')
#save_files(obj=nut9, name='Nut_field_log_phi_na_eddies_alone_max08_')
#save_files(obj=nut10, name='Nut_field_log_phi_na_eddies_alone_max01_')
save_files(obj=nut11, name='Nut_field_log_phi_na_eddies_alone_max08_min-01_')
save_files(obj=nut12, name='Nut_field_log_phi_na_eddies_alone_max2_min-005_')
#save_files(obj=Temp_s, name='Temp_field_linear_na_season1year_')
#save_files(obj=Temp1, name='Temp_field_linear_na_')
save_files(obj=Rad, name='Rad_field_na_season1year_')
save_files(obj=SSD, name='SSD_field_na_season1year_')


#with open( 'Temp_field_linear_na_6_26.txt', 'w') as f:
#  for i in range(lon.size):
#    for j in range(lat.size):
#      f.write(str(Temp[i,j]))
#      f.write(' ')
#  f.close()  
