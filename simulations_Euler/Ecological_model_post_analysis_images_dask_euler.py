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

def shannon(h):
  su=sum(h)
  if (su==0):
    shan = 0
  else:
    v=[g for g in h if g!=0]
    ps=np.array(v)/su
    shan=-sum(ps*np.log2(ps))
  return(shan)
def richness(h, Quotas, Vref):
  thresh_death=0#1/Vref
  r=sum([1 for k, j in enumerate(h) if j/Quotas[k]>thresh_death])
  return(r)

def local_richness(h, Quotas, Vref):
  thresh_death=0#1/Vref
  r=[k for k, j in enumerate(h) if j/Quotas[k]>thresh_death]
  return(r)

def argmax_function_main(u):
  if max(u)==0:
    res=400
  else:
    res=np.argmax(u)
  return res

def lognormal_sigma(x):
    x=x[(x != -np.inf) & (x > 0) & (x!=np.inf)]
    if x.size>3:
        shape, loc, scale = stats.lognorm.fit(x, floc=0)
    else:
        shape=0
    return shape
def find_maxes(suff_txt, range_t, gty):
  mxs=[]
  mxs_z=[]
  mxs_s=[]
  mxs_c=[]
  mxs_sig=[]
  for t in range_t:
    obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
    obs_mat=np.array(obs_mat)
    obs_mat=np.transpose(obs_mat, (1,0))
    chl_mat=load_matrix('chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
    chl_mat=np.array(chl_mat)
    chl_mat=np.transpose(chl_mat, (1,0))
    gt_list=['2', '3', '4', '5']
    if gty in gt_list:
        zoop_mat=load_matrix('zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
        zoop_mat=np.array(zoop_mat)
    else:
        zoop_mat=0
        Z_mass_mat=0
    
    B_mas=map(sum, obs_mat)
    B_mas=np.array(list(B_mas))
    S_mat=map(shannon, obs_mat)
    S_mat=np.array(list(S_mat))
    Z_mat=zoop_mat
    Sig_mat=map(lognormal_sigma, obs_mat)
    Sig_mat=np.array(list(Sig_mat))
    
    chl_mat=map(sum, chl_mat)
    chl_mat=np.array(list(chl_mat))

    mxs.append(np.nanmax(B_mas))
    mxs_z.append(np.nanmax(Z_mat))
    mxs_s.append(np.nanmax(S_mat))
    mxs_c.append(np.nanmax(chl_mat))
    mxs_sig.append(np.nanmax(Sig_mat))
  mx=max(mxs)
  mxz=max(mxs_z)
  mxs=max(mxs_s)
  mxc=max(mxs_c)
  mxsig=max(mxs_sig)
  return mx, mxz, mxs, mxc, mxsig

def unique_elements(list_of_lists):
    return list(set(element for sublist in list_of_lists for element in sublist))

def read_single_float(filepath):
    with open(filepath, 'r') as f:
        # .read() gets the content, .strip() removes \n or spaces
        content = f.read().strip()
    return float(content)

def func(u):
  t=u[0]
  ind_ord_l=u[1]
  current_palette_l=u[2]
  season_l=u[3]
  field_l=u[4]
  n_survivors1=u[5]
  suff_txt =u[6]
  suff_png=u[7]
  gty = u[8]
  cPCA=u[9]
  vm=u[10]
  vm_z=u[11]
  vm_s=u[12]
  vm_c=u[13]
  vm_sig=u[14]
  vm_r=u[15]
  vm_ch2c=u[16]
  Vref=u[17]

  step =24

  lenlof=125
  lenltf=145
  thresh_death=1.5*1e-5
  lonisf = np.linspace(5.e6/lenlof/2, 5.e6-5.e6/lenlof/2,lenlof, dtype=np.float32)
  latisf = np.linspace(5.e6/lenlof/2, 5.8*1.e6-5.e6/lenlof/2,lenltf, dtype=np.float32)
  
  seq_lat_l=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
  seq_lon_l=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]

  x_label_list_l = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
  y_label_list_l = ['60°N', '50°N' ,'40°N', '30°N', '20°N']
  def distance_bc(h):
    du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , obs_mat)
    return list(du)
  
  snap =np.zeros((len(lonisf), len(latisf)))
  obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
  obs_mat=np.array(obs_mat)
  obs_mat=np.transpose(obs_mat, (1,0))
  
  obs_mat_c=obs_mat*(106/16)*12.011

  gt_list=['2', '3', '4', '5']
  if gty in gt_list:
    zoop_mat=load_matrix('zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
    zoop_mat=np.array(zoop_mat)
  else:
    zoop_mat=0
    Z_mass_mat=0
  chl_mat=load_matrix('chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
  chl_mat=np.array(chl_mat)
  chl_mat=np.transpose(chl_mat, (1,0))


  chl_to_c_mat=chl_mat/obs_mat_c

  chl_mat= np.nansum(chl_mat, axis=1) 
  chl_mat=np.array(list(chl_mat))

  chl_to_c_mat_mean=np.nanmean(chl_to_c_mat, axis=1)

  def argmax_function(u):
    if max(u)==0:
      res=400
    else:
      res=np.argmax(u)
    return res
  snap = map(argmax_function, obs_mat)
  snap=np.array(list(snap))
  B_mas=map(sum, obs_mat)
  B_mas=np.array(list(B_mas))
  S_mat=map(shannon, obs_mat)
  S_mat=np.array(list(S_mat))
  Sig_mat=map(lognormal_sigma, obs_mat)
  Sig_mat=np.array(list(Sig_mat))

  Qs= load_vector('../simulations_PBM/Qps_'+num_exp+'.txt', sep=' ')

  R_mat=map(lambda x: richness(x, Qs, Vref), obs_mat)
  R_mat=np.array(list(R_mat))
  
  loc_R_mat=map(lambda x: local_richness(x, Qs, Vref), obs_mat)
  loc_R_mat=list(loc_R_mat)
  unique_surv=unique_elements(loc_R_mat)

  Z_mat=zoop_mat
  
  if gty in gt_list:
    Z_mass_mat=Z_mat.reshape((lenlof,lenltf))
    Z_mass_mat=np.transpose(Z_mass_mat)
  
  B_mass_mat=B_mas.reshape((lenlof,lenltf))
  Shan_mat=S_mat.reshape((lenlof,lenltf))
  snap1=snap.reshape((lenlof,lenltf))
  Ri_mat=R_mat.reshape((lenlof,lenltf))
  CHL_mass_mat=chl_mat.reshape((lenlof,lenltf))
  Sig_mat=Sig_mat.reshape((lenlof,lenltf))
  chl_to_c_mat_mean=chl_to_c_mat_mean.reshape((lenlof,lenltf))

  B_mass_mat=np.transpose(B_mass_mat)
  Shan_mat=np.transpose(Shan_mat)
  snap1=np.transpose(snap1)
  Ri_mat=np.transpose(Ri_mat)
  CHL_mass_mat=np.transpose(CHL_mass_mat)
  Sig_mat=np.transpose(Sig_mat)
  chl_to_c_mat_mean=np.transpose(chl_to_c_mat_mean)

  t_indi= str(round(t/step, 2))
  col_map=plt.get_cmap('viridis')
  fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  ax.imshow(B_mass_mat, vmin=0, vmax=vm)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Biomass (mmol/m3) time:'+t_indi+' days', fontsize=30)
  cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm), cmap=col_map), ax=ax)
  cbar0.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('biomass/biomass_'+t_indi+'_'+suff_png)
  plt.close()


  col_map=plt.get_cmap('cividis')
  fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  vmo=vm_ch2c
  ax.imshow(chl_to_c_mat_mean, vmin=0, vmax=vmo)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Chl/C (gChl/gC):'+t_indi+' days', fontsize=30)
  cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vmo), cmap=col_map), ax=ax)
  cbar0.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('biomass/chl-to-c_'+t_indi+'_'+suff_png)
  plt.close()


  col_map=plt.get_cmap('YlGn')
  fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  ax.imshow(CHL_mass_mat, vmin=0, vmax=vm_c, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('CHL (mg/m3) time:'+str(round(t/step,2))+' days', fontsize=30)
  cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_c), cmap=col_map), ax=ax)
  cbar0.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('biomass/chl_'+str(round(t/step,2))+'_'+suff_png)
  plt.close()

  if gty in gt_list:
    col_map=plt.get_cmap('viridis')
    fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
    ax.imshow(Z_mass_mat, vmin=0, vmax=vm_z)
    ax.set_xticks(seq_lon_l)
    ax.set_yticks(seq_lat_l)
    ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
    ax.set_yticklabels(y_label_list_l, fontsize=30)
    plt.title('Biomass zoop (mmol/m3) time:'+t_indi+' days', fontsize=30)
    cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_z), cmap=col_map), ax=ax)
    cbar0.ax.tick_params(labelsize=30)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    plt.savefig('biomass/biomass_zoop_'+t_indi+'_'+suff_png)
    plt.close()

  col_map=plt.get_cmap('winter')
  fig,ax=plt.subplots(figsize=(9,10))  
  ax.imshow(Shan_mat, vmin=0, vmax=vm_s, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Shannon index time:'+t_indi, fontsize=30)
  cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_s), cmap=col_map), ax=ax)
  cbar.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('shannon/shannon_'+t_indi+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('cool')
  fig,ax=plt.subplots(figsize=(9,10))
  ax.imshow(Sig_mat, vmin=0, vmax=vm_sig, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Sigma time:'+str(round(t/step,2)), fontsize=30)
  cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_sig), cmap=col_map), ax=ax)
  cbar.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('sigma/sigma_'+str(round(t/step,2))+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('magma')
  fig1,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  ax.imshow(Ri_mat, vmin=0, vmax=vm_r, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Richness time:'+t_indi, fontsize=30)
  cbar1=fig1.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_r),cmap=col_map), ax=ax)
  cbar1.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('richness_im/richness_'+t_indi+'_'+suff_png)
  plt.close()
  if cPCA=="1":
    bc_dist=map(distance_bc,  obs_mat)
    bc_dist=list(bc_dist)
    pca=PCA(n_components=3).fit(bc_dist)
    expl=pca.explained_variance_ratio_*100
    v=pca.transform(bc_dist)
    for i in range(3):
      lamdda=expl[i]/expl[0]
      v[:,i]=127.5*(1+lamdda*v[:,i]/max(abs(v[:,i])))
  
    h=[list(a) for a in v]
    c1 = np.array([[[u for u in h[i]] for i in np.arange(0, len(lonisf))*len(latisf)+j] for j in range(len(latisf))])
    c2 = c1.astype(int)

  values = range(400)
  colord = {cs:tuple(i*255 for i in current_palette_l[m]) for cs,m in enumerate(values)}
  colord[400]=(255,255,255)
  c = np.array([[colord[int(v)] for v in row] for row in snap1], dtype='B')

  fig, ax=plt.subplots(figsize=(9,10))
  plt.imshow(c)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.title(str(round(t/step))+' days', fontsize=30)  
  plt.savefig('im_seq/im_'+t_indi+'_'+suff_png)
  plt.close()
  if cPCA=="1":
    fig, ax=plt.subplots(figsize=(9,10))
    c3=np.flipud(c2)
    plt.imshow(c3)
    ax.set_xticks(seq_lon_l)
    ax.set_yticks(seq_lat_l)
    ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
    ax.set_yticklabels(y_label_list_l, fontsize=30)
    plt.title(str(round(t/step))+' days', fontsize=30)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    plt.savefig('im_seq/im_pca_'+t_indi+'_'+suff_png)
    plt.close()  
  if gty=='0' or gty=='1':
    Z_mass_mat=0
  
  return B_mass_mat, Ri_mat, Shan_mat,  obs_mat, Z_mass_mat, CHL_mass_mat, Sig_mat, chl_to_c_mat_mean, unique_surv

if __name__ == '__main__':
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
  dz2=str(sys.argv[15])
  vref=str(int(sys.argv[16]))
  t_type=str(sys.argv[17])
  year=int(sys.argv[18])
  init=str(sys.argv[19])
  offset=str(sys.argv[20])

  thresh_death=1.5*1e-5

  suff=num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_'+'vref'+vref+'_'+t_type
  if init!='0.1':
      suff+='_init-'+init
  if offset!='0':
      suff+='_offset-'+offset

  st=24
  suffix_txt = suff+'_euler.txt'
  suffix_pdf = suff+'_euler.pdf'
  suffix_png= suff+'_euler.png'

  Nc = load_vector('../simulations_PBM/Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Qs= load_vector('../simulations_PBM/Qps_'+num_exp+'.txt', sep=' ')
  Vs = load_vector('../simulations_PBM/Vs_'+num_exp+'.txt', sep=' ')
  mumax = load_vector('../simulations_PBM/mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Topt = load_vector('../simulations_PBM/Topts_'+num_exp+'.txt', sep=' ')
  Topts_pos = [271.15+4*i for i in range(10)]
  markers = ['o', 's', '+', 'x', '*', 'D', 'd', 'H', 'p', 'v']
  follow_B_species= load_matrix('follow_B/follow_B_species_'+suffix_txt, sep=' ')
  n_species_tot=len(follow_B_species)
  Nc_ord=[]
  Vs_ord=[]
  mumax_ord=[]
  Topt_ord=[]
  ind_ord=[]
  n_sp=int(n_spe)
  for i in range(4):
    s=np.argsort(mumax[(i*n_sp):(i*n_sp+n_sp)])+i*n_sp
    print(s)
    mumax_ord = mumax_ord+[mumax[j] for j in s]
    Nc_ord = Nc_ord+[Nc[j] for j in s]
    Vs_ord = Vs_ord+[Vs[j] for j in s]
    Topt_ord = Topt_ord + [markers[Topts_pos.index(Topt[j])] for j in s]
    ind_ord=ind_ord+list(s)
  greens=sns.color_palette("Greens", round(n_sp/(0.75)))
  blues=sns.color_palette("Blues", round(n_sp/(0.75)))
  reds=sns.color_palette("Reds", round(n_sp/(0.75)))
  purples=sns.color_palette("Purples", round(n_sp/(0.75)))
  random.seed(1)
  random.shuffle(greens)
  random.shuffle(blues)
  random.shuffle(reds)
  random.shuffle(purples)
  
  current_palette = greens[(len(greens)-1-n_sp):(len(greens)-1)] + blues[(len(greens)-1-n_sp):(len(greens)-1)] + reds[(len(greens)-1-n_sp):(len(greens)-1)] + purples[(len(greens)-1-n_sp):(len(greens)-1)]
  
  diats=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))])]
  idx = diats.index('Diatoms 93')
  current_palette[idx]=(143/255, 188/255, 143/255)

  n_survivors_file = 'n_survivors_'+suffix_txt
  with open(n_survivors_file) as f:
        n_survivors = f.readlines()
  n_survivors=int(n_survivors[0])
  n_steps=str(sys.argv[21])
  n_steps0=str(sys.argv[22])
  print(n_steps)
  print(n_steps0)
  mean_im=str(sys.argv[23])
  cPCA =str(sys.argv[24])
  range_years = range(int(n_steps), int(n_steps0), st*4)
  print(range_years)
  if len(range_years)>2:
    if trsp=='0':
      n_survivors0 = 8
    else:
      n_survivors0 = n_survivors
    vm=read_single_float('../simulations_PBM/max_biomass.txt')
    vm_z=read_single_float('../simulations_PBM/max_zoop.txt')
    vm_s=read_single_float('../simulations_PBM/max_shannon.txt')
    vm_sig=read_single_float('../simulations_PBM/max_sigma.txt')
    vm_r=read_single_float('../simulations_PBM/max_richness.txt')
    vm_c=read_single_float('../simulations_PBM/max_chl.txt')
    vm_ch2c=read_single_float('../simulations_PBM/max_chl-to-c.txt')
    argus = [(i, ind_ord, current_palette, season, field, n_survivors0, suffix_txt, suffix_png, GT, cPCA, vm, vm_z, vm_s, vm_c,vm_sig,vm_r, vm_ch2c, float(vref)) for i in range_years]
    n_cores = int(sys.argv[25]) 

    dask.config.set(scheduler='processes', num_workers = n_cores)
    result_ids = []
    for ar in argus:
      result_ids.append(dask.delayed(func)(ar))
    result_ids
    results = dask.compute(result_ids)
    
    
    if mean_im=='1':
      lenlo0=125
      lenlt0=145
      lenlo=125
      lenlt=145
      lenlo1=125
      lenlt1=145
      latis= np.linspace(5.e6/lenlo1, 5.8*1.e6-2*5.e6/lenlo1,lenlt0 )
      lonis = np.linspace(5.e6/lenlo1, 5*1.e6-2*5.e6/lenlo1, lenlo0)   
      latis = np.concatenate( (latis, np.array( [5.8*1.e6 - 5.e6/lenlo1/2] ) ) ) 
      lonis = np.concatenate( (lonis, np.array( [5*1.e6 - 5.e6/lenlo1/2] ) ) )

      
      GT_list=['2', '3', '4', '5']  

      N=len(results[0])
      mean_B = np.full((N, lenlt, lenlo), np.nan)
      mean_R = np.full((N, lenlt, lenlo), np.nan)
      mean_S = np.full((N, lenlt, lenlo), np.nan)
      mean_O = np.full((N, lenlt*lenlo,n_species_tot), np.nan)
      mean_CHL = np.full((N, lenlt, lenlo), np.nan)
      mean_Sig = np.full((N, lenlt, lenlo), np.nan)
      mean_chl_to_c = np.full((N, lenlt, lenlo), np.nan)
      tot_local_richness=[]
      if GT in GT_list:
          mean_Z=np.full((N, lenlt, lenlo), np.nan)
      for k in range(N):
            B = results[0][k][0]
            R = results[0][k][1]
            S = results[0][k][2]
            O = results[0][k][3]
            Z = results[0][k][4]
            C = results[0][k][5]
            Sig = results[0][k][6]
            chltoc = results[0][k][7]
            unique_surv = results[0][k][8]

            mean_B[k] = B
            mean_R[k] = R
            mean_S[k] = S
            mean_O[k] = O
            mean_CHL[k] = C
            mean_Sig[k] = Sig
            mean_chl_to_c[k] = chltoc

            tot_local_richness.append(unique_surv)

            if GT in GT_list:
                mean_Z[k] = Z

      mean_B = np.nanmean(mean_B, axis=0)
      mean_R = np.nanmean(mean_R, axis=0)
      mean_S = np.nanmean(mean_S, axis=0)
      mean_O = np.nanmean(mean_O, axis=0)
      mean_CHL = np.nanmean(mean_CHL, axis=0)
      mean_Sig = np.nanmean(mean_Sig, axis=0)
      mean_chl_to_c = np.nanmean(mean_chl_to_c, axis=0)

      if GT in GT_list:
        mean_Z = np.nanmean(mean_Z, axis=0)


      total_local_richness=len(unique_elements(tot_local_richness))

      # reshaping mean_O first to get same orientation as IBM model
      mean_O = mean_O.reshape((lenlo, lenlt, n_species_tot))
      mean_O = np.flip(mean_O, axis=1)
      mean_O = mean_O.reshape((lenlo*lenlt, n_species_tot))
      
      snap_O = map(argmax_function_main, mean_O)
      snap_O = np.array(list(snap_O))
      snap1_O= snap_O.reshape((lenlo,lenlt))
      snap1_O = np.transpose(snap1_O)
      snap1_O = np.flipud(snap1_O)
          
    
      def distance_bc_O(h):
        du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , mean_O)
        return list(du)
      if cPCA=="1":
        bc_dist_O=map(distance_bc_O, mean_O)
        bc_dist_O=list(bc_dist_O)
        pca_O=PCA(n_components=3).fit(bc_dist_O)
        expl_O=pca_O.explained_variance_ratio_*100
        v_O=pca_O.transform(bc_dist_O)
        for i in range(3):
          lamdda_O=expl_O[i]/expl_O[0]
          v_O[:,i]=127.5*(1+lamdda_O*v_O[:,i]/max(abs(v_O[:,i])))
        h_O=[list(a) for a in v_O]
        c1_O = np.array([[[u for u in h_O[i]] for i in np.arange(0, lenlo)*lenlt+j] for j in range(lenlt)])
        c2_O = c1_O.astype(int)

      values_O = range(400)
      colord_O = {cs:tuple(i*255 for i in current_palette[m]) for cs,m in enumerate(values_O)}
      colord_O[400] = (255,255,255)
      c_O = np.array([[colord_O[int(v)] for v in row] for row in snap1_O], dtype='B')
      seq_lat=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
      seq_lon=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]
      x_label_list = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
    
      y_label_list = ['60°N', '50°N' ,'40°N', '30°N', '20°N']
      pp = PdfPages('im_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(c_O)
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()
    
      if cPCA=="1":
        pp = PdfPages('im_pca_mean_'+suffix_pdf)
        fig,ax=plt.subplots(figsize=(9,10))
        c3_O = np.flipud(c2_O)
        ax.imshow(c3_O)
        ax.set_xticks(seq_lon)
        ax.set_yticks(seq_lat)
        ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
        ax.set_yticklabels(y_label_list, fontsize=30)
        plt.tight_layout(rect=[0,0.03,1,0.95])
        pp.savefig()
        pp.close()

      mx_R=  np.max(mean_R)
      mi_R = np.min(mean_R)
      mx_R_N=  np.max(mean_R[0:73,])
      mi_R_N= np.min(mean_R[0:73,])
      mx_R_S=np.max(mean_R[73:145,])
      mi_R_S = np.min(mean_R[73:145,])

      coexist_file = 'n_coexist_max_'+suffix_txt
      with open(coexist_file, 'w') as fl:
        fl.write(str(mx_R))
      col_map=plt.get_cmap('magma')
      pp = PdfPages('richness_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_R, vmin=0, vmax=mx_R, cmap=col_map)
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_R),cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()
  
      
      mx_B = np.max(mean_B)
      mi_B = np.min(mean_B)
      mx_B_N=  np.max(mean_B[0:73,])
      mi_B_N= np.min(mean_B[0:73,])
      mx_B_S=np.max(mean_B[73:145,])
      mi_B_S = np.min(mean_B[73:145,])

      col_map=plt.get_cmap('viridis')
      pp = PdfPages('biomass_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_B, vmin=0, vmax=mx_B, cmap=col_map)
      plt.title('Mean Biomass (mmol/m2)')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_B), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()

      col_map=plt.get_cmap('cividis')
      pp = PdfPages('chl_to_c_mean_'+suffix_pdf)
      mean_chl_to_c[~np.isfinite(mean_chl_to_c)]=0.0
      mean_chl_to_c[mean_chl_to_c<0]=0.0
      fig,ax=plt.subplots(figsize=(9,10))
      mx_chltoc=np.nanmax(mean_chl_to_c)
      ax.imshow(mean_chl_to_c, vmin=0, vmax=mx_chltoc, cmap=col_map)
      plt.title('Mean chl/c (gchl/gC)')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_chltoc), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()

      mx_C = np.max(mean_CHL)
      mi_C = np.min(mean_CHL)
      mx_C_N=  np.max(mean_CHL[0:73,])
      mi_C_N= np.min(mean_CHL[0:73,])
      mx_C_S=np.max(mean_CHL[73:145,])
      mi_C_S = np.min(mean_CHL[73:145,])

      col_map=plt.get_cmap('YlGn')
      pp = PdfPages('CHL_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_CHL, vmin=0, vmax=mx_C, cmap=col_map)
      plt.title('Mean CHL (mg/m3)')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_C), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()

      
      if GT in GT_list:
        mx_Z = np.max(mean_Z)
        mi_Z = np.min(mean_Z)
        print(str(mx_Z))
        col_map=plt.get_cmap('viridis')
        pp = PdfPages('biomass_mean_zoop_'+suffix_pdf)
        fig,ax=plt.subplots(figsize=(9,10))
        ax.imshow(mean_Z, vmin=0, vmax=mx_Z)
        ax.set_xticks(seq_lon)
        ax.set_yticks(seq_lat)
        ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
        ax.set_yticklabels(y_label_list, fontsize=30)
        cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_Z), cmap=col_map), ax=ax)
        cbar.ax.tick_params(labelsize=30)
        plt.tight_layout(rect=[0,0.03,1,0.95])
        pp.savefig()
        pp.close()

      mx_S =  np.max(mean_S)
      mi_S = np.min(mean_S)
      mx_S_N=  np.max(mean_S[0:73,])
      mi_S_N= np.min(mean_S[0:73,])
      mx_S_S=np.max(mean_S[73:145,])
      mi_S_S = np.min(mean_S[73:145,])

      col_map=plt.get_cmap('winter')
      pp = PdfPages('shannon_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_S, vmin=0, vmax=mx_S, cmap=col_map)
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_S), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])
    
      pp.savefig()
      pp.close()

      mx_Sig =  np.max(mean_Sig)
      mi_Sig = np.min(mean_Sig)
      mx_Sig_N=  np.max(mean_Sig[0:73,])
      mi_Sig_N= np.min(mean_Sig[0:73,])
      mx_Sig_S=np.max(mean_Sig[73:145,])
      mi_Sig_S = np.min(mean_Sig[73:145,])

      col_map=plt.get_cmap('cool')
      pp = PdfPages('sigma_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_Sig, vmin=0, vmax=mx_Sig, cmap=col_map)
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_Sig), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      plt.tight_layout(rect=[0,0.03,1,0.95])

      pp.savefig()
      pp.close()



      filename = 'mean_stats_'+suffix_txt
      fi = open(filename,'w')
      fi.write("MaxR: " + str(mx_R) + '\n')
      fi.write("MeanR: " + str(np.mean(mean_R)) +'\n')
      fi.write("MinR: " + str(mi_R) + '\n')
      fi.write("MaxB: " + str(mx_B) + '\n')
      fi.write("MeanB: " + str(np.mean(mean_B)) +'\n')
      fi.write("MinB: " + str(mi_B) + '\n')
      fi.write("MaxS: " + str(mx_S) + '\n')
      fi.write("MeanS: " + str(np.mean(mean_S)) +'\n')
      fi.write("MinS: " + str(mi_S) + '\n')
      fi.write("MaxCHL: " + str(mx_C) + '\n')
      fi.write("MeanCHL: " + str(np.mean(mean_CHL)) +'\n')
      fi.write("MinCHL: " + str(mi_C) + '\n')
      fi.write("MaxSig: " + str(mx_Sig) + '\n')
      fi.write("MeanSig: " + str(np.mean(mean_Sig)) +'\n')
      fi.write("MinSig: " + str(mi_Sig) + '\n')
      fi.write("TotLoc: " + str(total_local_richness) + '\n')

      fi.write("MaxR_N: " + str(mx_R_N) + '\n')
      fi.write("MeanR_N: " + str(np.mean(mean_R[0:73, :])) +'\n')
      fi.write("MinR_N: " + str(mi_R_N) + '\n')
      fi.write("MaxB_N: " + str(mx_B_N) + '\n')
      fi.write("MeanB_N: " + str(np.mean(mean_B[0:73, :])) +'\n')
      fi.write("MinB_N: " + str(mi_B_N) + '\n')
      fi.write("MaxS_N: " + str(mx_S_N) + '\n')
      fi.write("MeanS_N: " + str(np.mean(mean_S[0:73, :])) +'\n')
      fi.write("MinS_N: " + str(mi_S_N) + '\n')
      fi.write("MaxCHL_N: " + str(mx_C_N) + '\n')
      fi.write("MeanCHL_N: " + str(np.mean(mean_CHL[0:73, :])) +'\n')
      fi.write("MinCHL_N: " + str(mi_C_N) + '\n')
      fi.write("MaxSig_N: " + str(mx_Sig_N) + '\n')
      fi.write("MeanSig_N: " + str(np.mean(mean_Sig[0:73, :])) +'\n')
      fi.write("MinSig_N: " + str(mi_Sig_N) + '\n')

      fi.write("MaxR_S: " + str(mx_R_S) + '\n')
      fi.write("MeanR_S: " + str(np.mean(mean_R[73:145, :])) +'\n')
      fi.write("MinR_S: " + str(mi_R_S) + '\n')
      fi.write("MaxB_S: " + str(mx_B_S) + '\n')
      fi.write("MeanB_S: " + str(np.mean(mean_B[73:145, :])) +'\n')
      fi.write("MinB_S: " + str(mi_B_S) + '\n')
      fi.write("MaxS_S: " + str(mx_S_S) + '\n')
      fi.write("MeanS_S: " + str(np.mean(mean_S[73:145, :])) +'\n')
      fi.write("MinS_S: " + str(mi_S_S) + '\n')
      fi.write("MaxCHL_S: " + str(mx_C_S) + '\n')
      fi.write("MeanCHL_S: " + str(np.mean(mean_CHL[73:145, :])) +'\n')
      fi.write("MinCHL_S: " + str(mi_C_S) + '\n')
      fi.write("MaxSig_S: " + str(mx_Sig_S) + '\n')
      fi.write("MeanSig_S: " + str(np.mean(mean_Sig[73:145, :])) +'\n')
      fi.write("MinSig_S: " + str(mi_Sig_S) + '\n')

      fi.close()
  
      write_matrix(mean_R, 'mean_Richness_'+suffix_txt, ' ')
      write_matrix(mean_B, 'mean_Biomass_'+suffix_txt, ' ')
      write_matrix(mean_S, 'mean_Shannon_'+suffix_txt, ' ')  
      write_matrix(mean_CHL, 'mean_CHL_'+suffix_txt, ' ')
      write_matrix(mean_Sig, 'mean_sigma_'+suffix_txt, ' ')
      write_matrix(snap1_O, 'mean_dom_'+suffix_txt, ' ')
      write_matrix(mean_O, 'mean_biogeography_'+suffix_txt, ' ')
      write_matrix(mean_chl_to_c, 'mean_chl_to_c_'+suffix_txt, ' ')
