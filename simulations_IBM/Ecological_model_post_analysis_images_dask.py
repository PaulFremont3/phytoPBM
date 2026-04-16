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
#import imageio
import sys
import random
from multiprocessing import Pool
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.lines as mlines
from multiprocessing import set_start_method
from multiprocessing import get_context
import dask.multiprocessing
import scipy.stats as stats
#import ray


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
#def distance_bc(h):
#  du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , obs_mat)
#  return list(du)
def shannon(h):
  su=sum(h)
  if (su==0):
    shan = 0
  else:
    v=[g for g in h if g!=0]
    ps=np.array(v)/su
    shan=-sum(ps*np.log2(ps))
  return(shan)
#def richness(h):
#  thresh_death=1e-6
#  r=sum([1 for j in h if j>thresh_death])
#  return(r)  
def richness(h, Quotas, Vref):
  thresh_death=0#1/Vref
  r=sum([1 for k, j in enumerate(h) if j/Quotas[k]>thresh_death])
  return(r)
def local_richness(h, Quotas, Vref):
  thresh_death=0#1/Vref
  r=[k for k, j in enumerate(h) if j/Quotas[k]>thresh_death]
  return(r)

#r=sum([1 for j in h if j!=0])
#  return(r)
def argmax_function_main(u):
  if max(u)==0:
    res=400
  else:
    res=np.argmax(u)
  return res


def lognormal_sigma(x):
    #x=[u for u in x if u != -np.inf and u != 0 and u>0 and u!= np.inf]
    x=x[(x != -np.inf) & (x > 0) & (x!=np.inf)]#[u for u in x if u != -np.inf and u != 0 and u>0 and u!= np.inf]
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
    
    chl_mat=load_matrix('chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
    chl_mat=np.array(chl_mat)
    #obs_mat=np.transpose(obs_mat, (1,0))
    gt_list=['2', '3', '4', '5']
    if gty in gt_list:
        zoop_mat=load_matrix('zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
        zoop_mat=np.array(zoop_mat)
    else:
        zoop_mat=0
        Z_mat=0
    B_mas=map(sum, obs_mat)
    B_mas=np.array(list(B_mas))
    
    lenlof=125
    lenltf=145
    B_mass_mat=B_mas.reshape((lenlof,lenltf))
    B_mass_mat=np.transpose(B_mass_mat)
    B_mass_mat=np.flipud(B_mass_mat)
    #B_mass_mat=B_mass_mat[1:lenltf,:]
    #B_mass_mat=B_mass_mat[:,0:(lenlof-1)]

    S_mat=map(shannon, obs_mat)
    S_mat=np.array(list(S_mat))
    if gty in gt_list:
        Z_mat=zoop_mat
        Z_mat=Z_mat.reshape((lenlof,lenltf))
    else:
        Z_mat=zoop_mat
    CHLA_mat=chl_mat
    CHLA_mat=CHLA_mat.reshape((lenlof,lenltf))
    Sig_mat=map(lognormal_sigma, obs_mat)
    Sig_mat=np.array(list(Sig_mat))   

    mxs.append(np.nanmax(B_mass_mat))
    mxs_z.append(np.nanmax(Z_mat))
    mxs_s.append(np.nanmax(S_mat))
    mxs_c.append(np.nanmax(CHLA_mat))
    mxs_sig.append(np.nanmax(Sig_mat))
  mx=max(mxs)
  if gty in gt_list:
    mxz=max(mxs_z)
  else:
    mxz=1
  mxs=max(S_mat)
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
  #print(t)
  ind_ord_l=u[1]
  current_palette_l=u[2]
  season_l=u[3]
  field_l=u[4]
  n_survivors1=u[5]
  suff_txt =u[6]
  suff_png=u[7]
  gty = str(u[8])
  cPCA=u[9]
  vm=u[10]
  vm_z=u[11]
  vm_s=u[12]
  vm_c=u[13]
  vm_sig=u[14]
  vm_r=u[15]
  Vref=u[16]
  step =24
  

  #lenlof=63##125/2
  #lenltf=73##145/2
  lenlof=125
  lenltf=145
  lonisf = np.linspace(5.e6/lenlof/2, 5.e6-5.e6/lenlof/2,lenlof, dtype=np.float32)
  latisf = np.linspace(5.e6/lenlof/2, 5.8*1.e6-5.e6/lenlof/2,lenltf, dtype=np.float32)
  
  seq_lat_l=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
  #seq_lon = [round(63*i*10/(62-10)-10*63/(66-10)) for i in range(1, 6)]
  #seq_lon.reverse()
  seq_lon_l=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]

  x_label_list_l = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
  y_label_list_l = ['60°N', '50°N' ,'40°N', '30°N', '20°N']
  def distance_bc(h):
    du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , obs_mat)
    return list(du)
  #def shannon(h):
  #  su=sum(h)
  #  if (su==0):
  #    shan = 0
  #  else:
  #    v=[g for g in h if g!=0]
  #    ps=np.array(v)/su
  #    shan=-sum(ps*np.log2(ps))
  #  return(shan)
  #def richness(h):
  #  r=sum([1 for j in h if j!=0])
  #  return(r)
  snap =np.zeros((len(lonisf), len(latisf)))
  obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
  obs_mat=np.array(obs_mat)
  gt_list=['2', '3', '4', '5']
  if gty in gt_list:
    zoop_mat=load_matrix('zoop_matrices/zoop_mat_'+str(t)+'_'+suff_txt, sep=' ')
    zoop_mat=np.array(zoop_mat)
  else:
    zoop_mat=0
    Z_mass_mat=0
  chl_mat=load_matrix('chl_matrices/chl_mat_'+str(t)+'_'+suff_txt, sep=' ')
  chl_mat=np.array(chl_mat)
  chl_mat[np.isnan(chl_mat)]=0
  chl_mat[chl_mat>10]=0
  chl_mat[chl_mat<0]=0
  #  print(str(t))
  #perm=np.array(ind_ord)
  #obs_mat=obs_mat[:, perm]
  def argmax_function(u):
    if max(u)==0:
      res=400
    else:
      res=np.argmax(u)
    return res
  
 #def richness(h):
  #  thresh_death=1e-6
  #  r=sum([1 for j in h if j>thresh_death])
  #  return(r)

  snap = map(argmax_function, obs_mat)
  snap=np.array(list(snap))
  B_mas=map(sum, obs_mat)
  B_mas=np.array(list(B_mas))
  S_mat=map(shannon, obs_mat)
  S_mat=np.array(list(S_mat))
  Sig_mat=map(lognormal_sigma, obs_mat)
  Sig_mat=np.array(list(Sig_mat))

  Qs= load_vector('Qps_'+num_exp+'.txt', sep=' ')

  R_mat=map(lambda x: richness(x, Qs, Vref), obs_mat)
  R_mat=np.array(list(R_mat))

  loc_R_mat=map(lambda x: local_richness(x, Qs, Vref), obs_mat)
  loc_R_mat=list(loc_R_mat)
  unique_surv=unique_elements(loc_R_mat)
  
  Z_mat=zoop_mat
  
  #if gty=='2':
  #  Z_mass_mat=Z_mat.reshape((lenltf,lenlof))
  #B_mass_mat=B_mas.reshape((lenltf,lenlof))
  #Shan_mat=S_mat.reshape((lenltf,lenlof))
  #snap1=snap.reshape((lenltf,lenlof))
  #Ri_mat=R_mat.reshape((lenltf,lenlof))
  #with open('test_zoop.txt', 'w') as f:
     #   f.write('ok0 ')
     #   f.write(gty)
  #f.close()
  if gty in gt_list:
    #with open('test_zoop.txt' ,'w') as f:
    #    f.write('ok')

    Z_mass_mat=Z_mat.reshape((lenlof,lenltf))
    Z_mass_mat=np.transpose(Z_mass_mat)
    Z_mass_mat = np.flipud(Z_mass_mat)
    #with open('test_zoop.txt' ,'w') as f:
    #    f.write(str(Z_mass_mat.shape[0]))
    #    f.write(' ')
    #    f.write(str(Z_mass_mat.shape[1]))
  B_mass_mat=B_mas.reshape((lenlof,lenltf))
  Shan_mat=S_mat.reshape((lenlof,lenltf))
  snap1=snap.reshape((lenlof,lenltf))
  Ri_mat=R_mat.reshape((lenlof,lenltf))
  CHL_mass_mat=chl_mat.reshape((lenlof,lenltf))
  Sig_mat=Sig_mat.reshape((lenlof,lenltf))
  #if gty=='2':
         #       Z_mass_mat=np.transpose(Z_mass_mat)
  B_mass_mat=np.transpose(B_mass_mat)
  Shan_mat=np.transpose(Shan_mat)
  snap1=np.transpose(snap1)
  Ri_mat=np.transpose(Ri_mat)
  CHL_mass_mat=np.transpose(CHL_mass_mat)
  Sig_mat=np.transpose(Sig_mat)
  #B_mass_mat = np.fliplr(np.flipud(B_mass_mat))
  #Shan_mat = np.fliplr(np.flipud(Shan_mat))
  #snap1 = np.fliplr(np.flipud(snap1))
  #Ri_mat = np.fliplr(np.flipud(Ri_mat))
  #if gty=='2':
  #  Z_mass_mat = np.flipud(Z_mass_mat)
  B_mass_mat = np.flipud(B_mass_mat)
  Shan_mat = np.flipud(Shan_mat)
  snap1 = np.flipud(snap1)
  Ri_mat = np.flipud(Ri_mat)
  CHL_mass_mat = np.flipud(CHL_mass_mat)
  Sig_mat=np.flipud(Sig_mat)
  #write_matrix(B_mass_mat, 'test_mat_'+str(t)+'_'+suff_txt, sep=' ')
  #B_mass_mat =np.zeros((50,100))
  #Shan_mat=np.zeros((50,100))
  #B_mass_mat =np.zeros((50,100))
  #Shan_mat=np.zeros((50,100))
  #snap1 =np.zeros((50,100))
  #c=0
  #for i in range(50):
  #       for j in range(100):
  #               B_mass_mat[i,j]=B_mas[c]
  #               Shan_mat[i,j]=S_mat[c]
  #               snap1[i,j]=snap[c]
  #               c=c+1
  #snap1=snap1
  #Bmat=B_mass_mat
  #Shan_mat=Shan_mat
  #Ri_mat=Ri_mat
  #print('Max B')
  #print(np.max(B_mass_mat))
  #filename = 'follow_maxBnR.txt'
  #fi = open(filename,'a')
  #fi.write("MaxB: " + str(np.max(B_mass_mat)) + '\n')
  #fi.close()
  col_map=plt.get_cmap('viridis')
  fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  #B_mass_mat=B_mass_mat[1:lenltf,:]
  #B_mass_mat=B_mass_mat[:,0:(lenlof-1)]
  ax.imshow(B_mass_mat, vmin=0, vmax=vm)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  #ax.xticks(rotation='vertical')
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Biomass (mmol/m3) time:'+str(round(t/step,2))+' days', fontsize=30)
  cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm), cmap=col_map), ax=ax)
  cbar0.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('biomass/biomass_'+str(round(t/step,2))+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('YlGn')
  fig0,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  #B_mass_mat=B_mass_mat[1:lenltf,:]
  #B_mass_mat=B_mass_mat[:,0:(lenlof-1)]
  ax.imshow(CHL_mass_mat, vmin=0, vmax=vm_c, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  #ax.xticks(rotation='vertical')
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
    #ax.xticks(rotation='vertical')
    ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
    ax.set_yticklabels(y_label_list_l, fontsize=30)
    plt.title('Biomass zoop (mmol/m3) time:'+str(round(t/step,2))+' days', fontsize=30)
    cbar0=fig0.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_z), cmap=col_map), ax=ax)
    cbar0.ax.tick_params(labelsize=30)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    plt.savefig('biomass/biomass_zoop_'+str(round(t/step,2))+'_'+suff_png)
    plt.close()

  col_map=plt.get_cmap('winter')
  fig,ax=plt.subplots(figsize=(9,10))  
  #Shan_mat=Shan_mat[1:lenltf,:]
  ax.imshow(Shan_mat, vmin=0, vmax=vm_s, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Shannon index time:'+str(round(t/step,2)), fontsize=30)
  cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_s), cmap=col_map), ax=ax)
  cbar.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('shannon/shannon_'+str(round(t/step,2))+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('cool')
  fig,ax=plt.subplots(figsize=(9,10))
  #Shan_mat=Shan_mat[1:lenltf,:]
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

  #print('Max R')
  #print(np.max(Ri_mat))
  #filename = 'follow_maxBnR.txt'
  #fi = open(filename,'a')
  #fi.write("MaxR: " + str(np.max(Ri_mat)) + '\n')
  #fi.close()
  col_map=plt.get_cmap('magma')
  fig1,ax=plt.subplots(figsize=(9,10), sharey=True,sharex=True)
  #Ri_mat=Ri_mat[1:lenltf,:]
  ax.imshow(Ri_mat, vmin=0, vmax=vm_r, cmap=col_map)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  #ax.xticks(rotation='vertical')
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.title('Richness time:'+str(round(t/step,2)), fontsize=30)
  cbar1=fig1.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=vm_r),cmap=col_map), ax=ax) # used to be vmax=n_survivors1
  cbar1.ax.tick_params(labelsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('richness_im/richness_'+str(round(t/step,2))+'_'+suff_png)
  plt.close()
  if cPCA=="1":
    bc_dist=map(distance_bc,  obs_mat)
    bc_dist=list(bc_dist)
    pca=PCA(n_components=3).fit(bc_dist)
    #u=pca.fit(bc_dist)
    expl=pca.explained_variance_ratio_*100
    v=pca.transform(bc_dist)
    for i in range(3):
      #v[:,i]=(v[:,i]-min(v[:,i]))*255*(expl[i]/expl[0])/(max(v[:,i])-min(v[:,i]))
      lamdda=expl[i]/expl[0]
      v[:,i]=127.5*(1+lamdda*v[:,i]/max(abs(v[:,i])))
  
    h=[list(a) for a in v]
    c1 = np.array([[[u for u in h[i]] for i in np.arange(0, len(lonisf))*len(latisf)+j] for j in range(len(latisf))])
    c2 = c1.astype(int)
    #print(len(h))
    #values = list(ind_ord_l)
  values = range(400)
  colord = {cs:tuple(i*255 for i in current_palette_l[m]) for cs,m in enumerate(values)}
  colord[400]=(255,255,255)
  c = np.array([[colord[int(v)] for v in row] for row in snap1], dtype='B')
  #c= np.array([[colord[int(v)] for v in row] for row in snap], dtype='B')
  #     c1 = np.array([[[u for u in h[i]] for i in range(j*20, j*20+20)] for j in range(10)])
  #c = np.array([[snap[i] for i in np.arange(0, len(latis))*len(lonis)+j] for j in range(len(lonis))])
  #c1 = np.array([[[u for u in h[i]] for i in np.arange(0, len(lonisf))*len(latisf)+j] for j in range(len(latisf))])
  #c2 = c1.astype(int)
  #c3 = np.transpose(c2, axes=(1,0,2))
  
  #c = np.flipud(c)
  fig, ax=plt.subplots(figsize=(9,10))
  #c=c[1:lenltf,:]
  plt.imshow(c)
  ax.set_xticks(seq_lon_l)
  ax.set_yticks(seq_lat_l)
  #ax.xticks(rotation='vertical')
  ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
  ax.set_yticklabels(y_label_list_l, fontsize=30)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.title(str(round(t/step,2))+' days', fontsize=30)  
  plt.savefig('im_seq/im_'+str(round(t/step,2))+'_'+suff_png)
  #plt.close()
  #c3 = np.flipud(c3)
  if cPCA=="1":
    fig, ax=plt.subplots(figsize=(9,10))
    #c3=c3[1:lenltf,:]
    c3=np.flipud(c2)
    plt.imshow(c3)
    ax.set_xticks(seq_lon_l)
    ax.set_yticks(seq_lat_l)
    #ax.xticks(rotation='vertical')
    ax.set_xticklabels(x_label_list_l, fontsize=30, rotation='vertical')
    ax.set_yticklabels(y_label_list_l, fontsize=30)
    plt.title(str(round(t/step,2))+' days', fontsize=30)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    plt.savefig('im_seq/im_pca_'+str(round(t/step,2))+'_'+suff_png)
    #plt.close()  
  if gty=='0' or gty=='1':
    Z_mass_mat=0
  return B_mass_mat, Ri_mat, Shan_mat,  obs_mat, Z_mass_mat, CHL_mass_mat, Sig_mat, unique_surv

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
  vref=str(sys.argv[15])
  nytraj=str(sys.argv[16])
  year=int(sys.argv[17])
  
  print(GT)

  st=24
  suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'.txt'
  suffix_pdf = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'.pdf'
  suffix_png= num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'.png'
  Nc = load_vector('Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Vs = load_vector('Vs_'+num_exp+'.txt', sep=' ')
  Qs= load_vector('Qps_'+num_exp+'.txt', sep=' ')
  mumax = load_vector('mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Topt = load_vector('Topts_'+num_exp+'.txt', sep=' ')
  Topts_pos = [271.15+4*i for i in range(10)]
  #Topts_pos = list(np.linspace(1+273.15, 25+273.15, 10))
  #Topts_pos = [round(To, 3) for To in Topts_pos]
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
  
  #current_palette =sns.color_palette("Greens", n_sp)+ sns.color_palette("Blues", n_sp)+sns.color_palette("Reds", n_sp)+ sns.color_palette("Purples", n_sp)
  current_palette = greens[(len(greens)-1-n_sp):(len(greens)-1)] + blues[(len(greens)-1-n_sp):(len(greens)-1)] + reds[(len(greens)-1-n_sp):(len(greens)-1)] + purples[(len(greens)-1-n_sp):(len(greens)-1)]
  
  diats=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))])]
  idx = diats.index('Diatoms 93')
  current_palette[idx]=(143/255, 188/255, 143/255)

  n_survivors_file = 'n_survivors_'+suffix_txt
  with open(n_survivors_file) as f:
        n_survivors = f.readlines()
  n_survivors=int(n_survivors[0])
  n_steps=str(sys.argv[18])
  n_steps0=str(sys.argv[19])
  print(n_steps)
  print(n_steps0)
  mean_im=str(sys.argv[20])
  cPCA =str(sys.argv[21])
  range_years = range(int(n_steps), int(n_steps0), 96)
  print(range_years)
  #set_start_method("spawn")
  if len(range_years)>2:
    if trsp=='0':
      n_survivors0 = 8
    else:
      n_survivors0 = n_survivors 
    #vm, vm_z, vm_s, vm_c, vm_sig=find_maxes(suffix_txt, range_years, GT)
    print('maxes')
    vm=read_single_float('max_biomass.txt')
    vm_z=read_single_float('max_zoop.txt')
    vm_s=read_single_float('max_shannon.txt')
    vm_sig=read_single_float('max_sigma.txt')
    vm_r=read_single_float('max_richness.txt')
    vm_c=read_single_float('max_chl.txt')
    print(vm)
    print(vm_z)
    print(vm_s)
    print(vm_sig)
    argus = [(i, ind_ord, current_palette, season, field, n_survivors0, suffix_txt, suffix_png, GT, cPCA, vm, vm_z, vm_s, vm_c,vm_sig,vm_r, float(vref)) for i in range_years]
    n_cores = int(sys.argv[22]) 
    #ray.init(num_cpus=n_cores)
    #print(n_cores)
    #p=get_context("spawn").Pool(n_cores)
    #with p as pool:
    #  results = pool.map(func, argus)
    #p.close()
    #result_ids = []
    #for ar in argus:
    #  result_ids.append(func.remote(ar))
    #results = ray.get(result_ids)
    # with dask
    t1=time.time()
    dask.config.set(scheduler='processes', num_workers = n_cores)
    result_ids = []
    for ar in argus:
      result_ids.append(dask.delayed(func)(ar))
    result_ids
    results = dask.compute(result_ids)
    t2=time.time()
    print('compute_time:')
    print(str(n_cores))
    print(str(t2-t1))
    
    
    if mean_im=='1':
      lenlo0=125
      lenlt0=145
      lenlo=125
      lenlt=145
      lenlo1=125
      lenlt1=145
      latis= np.linspace(5.e6/lenlo1, 5.8*1.e6-2*5.e6/lenlo1,lenlt0 )
      lonis = np.linspace(5.e6/lenlo1, 5*1.e6-2*5.e6/lenlo1, lenlo0)   
      #last grid point is smaller
      latis = np.concatenate( (latis, np.array( [5.8*1.e6 - 5.e6/lenlo1/2] ) ) ) 
      lonis = np.concatenate( (lonis, np.array( [5*1.e6 - 5.e6/lenlo1/2] ) ) )
      #last grid point is smaller
      
      GT_list=['2', '3', '4', '5']    
      mean_B = np.zeros((lenlt,lenlo))
      mean_R = np.zeros((lenlt,lenlo))
      mean_S = np.zeros((lenlt,lenlo))
      mean_CHL = np.zeros((lenlt,lenlo))
      mean_O = np.zeros((lenlt*lenlo,n_species_tot))
      mean_Sig=np.zeros((lenlt,lenlo))
      if GT in GT_list:
        mean_Z = np.zeros((lenlt,lenlo))
      tot_local_richness=[]
      N = len(results[0])
      for k in range(N):
        B = results[0][k][0]
        R = results[0][k][1]
        S = results[0][k][2]
        O = results[0][k][3]
        Z = results[0][k][4]
        C = results[0][k][5]
        Sig= results[0][k][6]
        unique_surv=results[0][k][7]
        tot_local_richness.append(unique_surv)
        mean_B = np.add(mean_B,B)
        mean_R = np.add(mean_R,R)
        mean_S = np.add(mean_S,S)
        mean_O = np.add(mean_O,O)
        mean_CHL = np.add(mean_CHL,C)
        mean_Sig = np.add(mean_Sig,Sig)
        if GT in GT_list:
          mean_Z = np.add(mean_Z,Z)
      mean_O = mean_O/N
      mean_B = mean_B/N
      mean_R = mean_R/N
      mean_S = mean_S/N
      mean_CHL = mean_CHL/N
      mean_Sig= mean_Sig/N
      if GT in GT_list:
        mean_Z = mean_Z/N
      
      total_local_richness=len(unique_elements(tot_local_richness))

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
          #v_O[:,i]=(v_O[:,i]-min(v_O[:,i]))*255*(expl_O[i]/expl_O[0])/(max(v_O[:,i])-min(v_O[:,i]))
          lamdda_O=expl_O[i]/expl_O[0]
          v_O[:,i]=127.5*(1+lamdda_O*v_O[:,i]/max(abs(v_O[:,i])))
        h_O=[list(a) for a in v_O]
        #print(len(h_O))
        c1_O = np.array([[[u for u in h_O[i]] for i in np.arange(0, lenlo)*lenlt+j] for j in range(lenlt)])
        c2_O = c1_O.astype(int)
      #print(len(latis)*len(lonis))
      #values_O = list(ind_ord)
      values_O = range(400)
      colord_O = {cs:tuple(i*255 for i in current_palette[m]) for cs,m in enumerate(values_O)}
      colord_O[400] = (255,255,255)
      c_O = np.array([[colord_O[int(v)] for v in row] for row in snap1_O], dtype='B')
      #c1_O = np.array([[[u for u in h_O[i]] for i in np.arange(0, lenlo)*lenlt+j] for j in range(lenlt)])
      #c2_O = c1_O.astype(int)
      #c3_O = np.transpose(c2_O, axes=(1,0,2))
      #c3_O = np.flipud(c3_O)
      #c_O = np.transpose(c_O)
      #c_O = np.flipud(c_O)
      #seq_lat = [round(73*i*10/(66-12)-12*73/(66-12)) for i in range(2, 7)]
      #seq_lat.reverse()
      seq_lat=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
      #seq_lon = [round(63*i*10/(62-10)-10*63/(66-10)) for i in range(1, 6)]
      #seq_lon.reverse()
      seq_lon=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]
      x_label_list = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
    
      y_label_list = ['60°N', '50°N' ,'40°N', '30°N', '20°N']
      pp = PdfPages('im_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      #c_O=c_O[1:73,:]
      ax.imshow(c_O)
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      #plt.title('Mean dominant species')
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
        #ax.xticks(rotation='vertical')
        ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
        ax.set_yticklabels(y_label_list, fontsize=30)
        #plt.title('Mean PCA')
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
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      #plt.title('Mean Richness')
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_R),cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      #plt.savefig('richness_mean_'+suffix_png)
      #plt.close()
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()
  
      mx_B = np.max(mean_B)
      mi_B = np.min(mean_B)
      mx_B_N=  np.max(mean_B[0:73,])
      mi_B_N= np.min(mean_B[0:73,])
      mx_B_S=np.max(mean_B[73:145,])
      mi_B_S = np.min(mean_B[73:145,])
      #print(str(mx_B))
      col_map=plt.get_cmap('viridis')
      pp = PdfPages('biomass_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_B, vmin=0, vmax=mx_B)
      plt.title('Mean Biomass (mmol/m2)')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_B), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      #plt.savefig('biomass_mean_'+suffix_png)
      #plt.close()
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()

      mx_C = np.max(mean_CHL)
      mi_C = np.min(mean_CHL)
      mx_C_N=  np.max(mean_CHL[0:73,])
      mi_C_N= np.min(mean_CHL[0:73,])
      mx_C_S=np.max(mean_CHL[73:145,])
      mi_C_S = np.min(mean_CHL[73:145,])
      #print(str(mx_B))
      col_map=plt.get_cmap('YlGn')
      pp = PdfPages('CHL_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_CHL, vmin=0, vmax=mx_C, cmap=col_map)
      plt.title('Mean CHL (mg/m3)')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_C), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      #plt.savefig('biomass_mean_'+suffix_png)
      #plt.close()
      plt.tight_layout(rect=[0,0.03,1,0.95])
      pp.savefig()
      pp.close()
      
      #GT_list=['2', '3', '4', '5']
      if GT in GT_list:
        mx_Z = np.max(mean_Z)
        mi_Z = np.min(mean_Z)
        print(str(mx_Z))
        col_map=plt.get_cmap('viridis')
        pp = PdfPages('biomass_mean_zoop_'+suffix_pdf)
        fig,ax=plt.subplots(figsize=(9,10))
        ax.imshow(mean_Z, vmin=0, vmax=mx_Z)
        #plt.title('Mean Biomass (mmol/m2)')
        ax.set_xticks(seq_lon)
        ax.set_yticks(seq_lat)
        #ax.xticks(rotation='vertical')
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
      #print(str(mx_B))
      col_map=plt.get_cmap('winter')#plt.get_cmap('cool')
      pp = PdfPages('shannon_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_S, vmin=0, vmax=mx_S, cmap=col_map)
      #plt.title('Mean Shannon index')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_S), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      #plt.savefig('shannon_mean_'+suffix_png)
      #plt.close()    
      plt.tight_layout(rect=[0,0.03,1,0.95])
    
      pp.savefig()
      pp.close()

      mx_Sig =  np.max(mean_Sig)
      mi_Sig = np.min(mean_Sig)
      mx_Sig_N=  np.max(mean_Sig[0:73,])
      mi_Sig_N= np.min(mean_Sig[0:73,])
      mx_Sig_S=np.max(mean_Sig[73:145,])
      mi_Sig_S = np.min(mean_Sig[73:145,])
      #print(str(mx_B))
      col_map=plt.get_cmap('cool')
      pp = PdfPages('sigma_mean_'+suffix_pdf)
      fig,ax=plt.subplots(figsize=(9,10))
      ax.imshow(mean_Sig, vmin=0, vmax=mx_Sig, cmap=col_map)
      #plt.title('Mean Shannon index')
      ax.set_xticks(seq_lon)
      ax.set_yticks(seq_lat)
      #ax.xticks(rotation='vertical')
      ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
      ax.set_yticklabels(y_label_list, fontsize=30)
      fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_Sig), cmap=col_map), ax=ax)
      cbar.ax.tick_params(labelsize=30)
      #plt.savefig('shannon_mean_'+suffix_png)
      #plt.close()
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
