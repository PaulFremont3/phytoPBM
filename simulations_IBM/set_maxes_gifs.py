#!/bin/env/usr/env python
import numpy as np
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import seaborn as sns
import pickle
import time
import copy
from sklearn.decomposition import PCA
import sys
import random
from multiprocessing import Pool
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.lines as mlines
from multiprocessing import set_start_method
from multiprocessing import get_context
import dask.multiprocessing
import scipy.stats as stats
def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
def load_matrix(name, sep):
    with open(name, 'r') as f:
        l = [[np.float64(num) for num in line.rstrip().split(sep)] for line in f]
    f.close()
    return(l)
def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [np.float64(num) for num in line.split(sep)]
    f.close()
    return(l)
def write_matrix(mat,name, sep):
    with open(name, 'w') as f:
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                f.write(str(mat[i,j]))
                f.write(sep)
            f.write('\n')
    f.close()

def write_number(num,name):
    with open(name, 'w') as f:
        f.write(str(num))
    f.close()
def richness(h, Quotas, Vref):
  thresh_death=0#1/Vref
  r=sum([1 for k, j in enumerate(h) if j>thresh_death])
  return(r)

def shannon(h):
  su=sum(h)
  if (su==0):
    shan = 0
  else:
    v=[g for g in h if g!=0]
    ps=np.array(v)/su
    shan=-sum(ps*np.log2(ps))
  return(shan)

def lognormal_sigma(x):
    x=x[(x != -np.inf) & (x > 0) & (x!=np.inf)]
    if x.size>3:
        shape, loc, scale = stats.lognorm.fit(x, floc=0)
    else:
        shape=0
    return shape

def find_maxes(suffixes_ibm,suffixes_euler, range_t, gty, type_m, dir_euler):
  distrib=np.empty(0)
  
  for suff_txt in suffixes_ibm:
    for t in range_t:
      if type_m=='biomass':
        obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
        obs_mat=np.array(obs_mat)
        B_mas=map(sum, obs_mat)
        B_mas=np.array(list(B_mas))
        B_mas=np.array(B_mas).ravel()
        distrib=np.concatenate((distrib, B_mas))
      elif type_m=='chl':
        chl_mat=load_matrix('chl_matrices/chl_mat_species_'+str(t)+'_'+suff_txt, sep=' ')
        chl_mat=np.array(chl_mat)
        chl_mat=map(sum, chl_mat)
        chl_mat=np.array(list(chl_mat))
        chl_mat=np.array(chl_mat).ravel()
        distrib=np.concatenate((distrib, chl_mat))
      elif type_m=='chl-to-c':
        chl_mat=load_matrix('chl_matrices/chl_mat_species_'+str(t)+'_'+suff_txt, sep=' ')
        chl_mat=np.array(chl_mat)
        chl_mat=map(sum, chl_mat)
        chl_mat=np.array(list(chl_mat))
        chl_mat=np.array(chl_mat).ravel()
        obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
        obs_mat=np.array(obs_mat)*(106/16)*12.011
        C_mas=map(sum, obs_mat)
        C_mas=np.array(list(C_mas))
        C_mas=np.array(C_mas).ravel()
        
        chl_to_c_mat=chl_mat/C_mas
        chl_to_c_mat=np.array(list(chl_to_c_mat))
        chl_to_c_mat=np.array(chl_to_c_mat).ravel()
        distrib=np.concatenate((distrib, chl_to_c_mat))
      elif type_m=='zoop':
        gt_list=['2', '3', '4', '5']
        if gty in gt_list:
          zoop_mat=load_matrix('zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
          zoop_mat=np.array(zoop_mat)
          zoop_mat=np.array(zoop_mat).ravel()
        else:
          zoop_mat=np.empty(0)
          Z_mat==np.empty(0)
        distrib=np.concatenate((distrib, zoop_mat))
      elif type_m=='shannon':
          obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          S_mat=map(shannon, obs_mat)
          S_mat=np.array(list(S_mat))
          S_mat=np.array(S_mat).ravel()
          distrib=np.concatenate((distrib, S_mat))
      elif type_m=='sigma':
          obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          Sig_mat=map(lognormal_sigma, obs_mat)
          Sig_mat=np.array(list(Sig_mat))
          Sig_mat=np.array(Sig_mat).ravel()
          distrib=np.concatenate((distrib, Sig_mat))
      elif type_m=='richness':
          obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          R_mat=map(lambda x: richness(x, 0, 0), obs_mat)
          R_mat=np.array(list(R_mat))
          R_mat=np.array(R_mat).ravel()
          print(np.max(R_mat))
          distrib=np.concatenate((distrib, R_mat))

      
  for suff_txt in suffixes_euler:
    for t in range_t:
      if type_m=='biomass':
        obs_mat=load_matrix(dir_euler+'species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
        obs_mat=np.array(obs_mat)
        obs_mat=np.transpose(obs_mat, (1,0))
        B_mas=map(sum, obs_mat)
        B_mas=np.array(list(B_mas))
        B_mas=np.array(B_mas).ravel()
        distrib=np.concatenate((distrib, B_mas))
      elif type_m=='chl':
        chl_mat=load_matrix(dir_euler+'chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
        chl_mat=np.array(chl_mat)
        chl_mat=np.transpose(chl_mat, (1,0))
        chl_mat= np.nansum(chl_mat, axis=1)
        chl_mat=np.array(chl_mat).ravel()
        distrib=np.concatenate((distrib, chl_mat))
      elif type_m=='chl-to-c':
        chl_mat=load_matrix(dir_euler+'chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
        chl_mat=np.array(chl_mat)
        chl_mat=np.transpose(chl_mat, (1,0))
        chl_mat=map(sum, chl_mat)
        chl_mat=np.array(list(chl_mat))
        chl_mat=np.array(chl_mat).ravel()
        obs_mat=load_matrix(dir_euler+'species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
        obs_mat=np.array(obs_mat)*(106/16)*12.011
        obs_mat=np.transpose(obs_mat, (1,0))
        C_mas=map(sum, obs_mat)
        C_mas=np.array(list(C_mas))
        C_mas=np.array(C_mas).ravel()
        chl_to_c_mat=chl_mat/C_mas
        chl_to_c_mat=np.array(list(chl_to_c_mat))
        chl_to_c_mat=np.array(chl_to_c_mat).ravel()
        distrib=np.concatenate((distrib, chl_to_c_mat))
      elif type_m=='zoop':
        gt_list=['2', '3', '4', '5']
        if gty in gt_list:
          zoop_mat=load_matrix(dir_euler+'zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
          zoop_mat=np.array(zoop_mat)
          zoop_mat=np.array(zoop_mat).ravel()
        else:
          zoop_mat=np.empty(0)
          Z_mat=np.empty(0)
        distrib=np.concatenate((distrib, zoop_mat))
      elif type_m=='shannon':
          obs_mat=load_matrix(dir_euler+'species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          obs_mat=np.transpose(obs_mat, (1,0))
          S_mat=map(shannon, obs_mat)
          S_mat=np.array(list(S_mat))
          S_mat=np.array(S_mat).ravel()
          distrib=np.concatenate((distrib, S_mat))
      elif type_m=='sigma':
          obs_mat=load_matrix(dir_euler+'species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          obs_mat=np.transpose(obs_mat, (1,0))
          Sig_mat=map(lognormal_sigma, obs_mat)
          Sig_mat=np.array(list(Sig_mat))
          Sig_mat=np.array(Sig_mat).ravel()
          distrib=np.concatenate((distrib, Sig_mat))
      elif type_m=='richness':
          obs_mat=load_matrix(dir_euler+'species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
          obs_mat=np.array(obs_mat)
          obs_mat=np.transpose(obs_mat, (1,0))
          R_mat=map(lambda x: richness(x, 0, 0), obs_mat)
          R_mat=np.array(list(R_mat))
          R_mat=np.array(R_mat).ravel()
          print(np.max(R_mat))
          distrib=np.concatenate((distrib, R_mat))
  if type_m in ['biomass', 'zoop', 'chl-to-c', 'chl']:
    print(np.max(distrib))
    print(np.percentile(distrib, 99))
    print(np.percentile(distrib, 99.5))
    print(np.percentile(distrib, 99.9))
    vmax=np.percentile(distrib, 99)
  else:
    vmax=np.max(distrib)
  return vmax


if __name__ == '__main__':
    type_m=str(sys.argv[1])
    gty=str(sys.argv[2])
    dir_euler=str(sys.argv[3])
    n_steps=str(sys.argv[4])
    n_steps0=str(sys.argv[5])
    
    print(type_m, flush=True)
    suffixes_ibm=['5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_2250000_10_1_5_1.0_dz2-0.45_vref1_1.0.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_2750000_10_1_5_1.0_dz2-0.45_vref10_1.0.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_30000000_10_1_5_1.0_dz2-0.45_vref100_1.0.txt']
    suffixes_euler=['5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref1_0_euler.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref10_0_euler.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref100_0_euler.txt']
    range_t = range(int(n_steps), int(n_steps0), 96)
    vmax=find_maxes(suffixes_ibm,suffixes_euler, range_t, gty, type_m, dir_euler)
    write_number(vmax, 'max_'+type_m+'.txt')

