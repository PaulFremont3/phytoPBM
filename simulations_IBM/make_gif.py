#!/bin/env/usr/env python
import numpy as np
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
import seaborn as sns
import pickle
import time
import copy
from sklearn.decomposition import PCA
import imageio
import sys
import random
from multiprocessing import Pool
import os.path as osp
num_exp=str(sys.argv[1])
season=str(sys.argv[2])
if (season=="1"):
    season=''
field=str(sys.argv[3])
nut_field=str(sys.argv[4])
T_field=str(sys.argv[5])
light=str(sys.argv[6])
SS=str(sys.argv[7])
trsp=str(sys.argv[8])
n_spe=str(sys.argv[9])
m0=str(sys.argv[10])
ny=str(sys.argv[11])
CC=str(sys.argv[12])
GT=str(sys.argv[13])
GR=str(sys.argv[14])
vref=str(sys.argv[15])
nytraj=str(sys.argv[16])
n_years=str(sys.argv[17])
n_years_end = str(sys.argv[18])
offset=float(sys.argv[19])
pca_gif=float(sys.argv[20])
add_title=str(sys.argv[21])
n_years0=int(n_years)
n_years1=int(n_years_end)
n_steps=365*(n_years1-n_years0)*24-2
suffix_png='_'+str(num_exp)+"_"+season+'_'+field+'_'+nut_field+'_'+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'.png'
suffix_gif='_'+str(num_exp)+"_"+season+'_'+field+'_'+nut_field+'_'+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'.gif'

if add_title!='0':
  suffix_gif0='_'+str(num_exp)+"_"+season+'_'+field+'_'+nut_field+'_'+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'_'+add_title+'.gif'
else:
  suffix_gif0=suffix_gif

print(suffix_png)
def make_gif(prefix, prefix1, suffix_png, suffix_gif, suffix_gif0, n_years0, n_steps, offset):
  filenames = [prefix+str(t/4+offset)+suffix_png for t in range(365*(n_years0)*4 ,365*(n_years0)*4+n_steps,16)]
  #[prefix+str(t/24+offset)+suffix_png for t in range(365*(n_years0)*24 ,365*(n_years0)*24+n_steps,96)]
  print(filenames[0])
  images = []
  for filename in filenames:
      if (osp.isfile(filename)):
          images.append(imageio.imread(filename))
  imageio.mimsave(prefix1+suffix_gif0, images)
  return(0)

if pca_gif=='1':
    list_prefix=['im_seq/im_', 'im_seq/im_pca_', 'biomass/biomass_', 'shannon/shannon_','richness_im/richness_']
    list_prefix1=['dominant_species_', 'pca_bray_curtis_', 'biomass_','shannon_', 'richness_']
else:
    list_prefix=['im_seq/im_', 'biomass/biomass_', 'shannon/shannon_','richness_im/richness_']
    list_prefix1=['dominant_species_', 'biomass_','shannon_', 'richness_']
if GT in ['2', '3', '4', '5']:
  list_prefix.append('biomass/biomass_zoop_')
  list_prefix1.append('biomass_zoop_')



for i in range(len(list_prefix)):
  pref=list_prefix[i]
  pref1=list_prefix1[i]
  make_gif(pref, pref1, suffix_png,suffix_gif,suffix_gif0, n_years0,n_steps, offset)
