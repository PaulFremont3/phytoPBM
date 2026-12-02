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
import imageio
import sys
import random
from multiprocessing import Pool
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.lines as mlines
from multiprocessing import set_start_method
from multiprocessing import get_context

def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
def load_matrix(name, sep):
    with open(name, 'r') as f:
        l = [[np.float(num) for num in line.rstrip().split(sep)] for line in f]
    f.close()
    return(l)
def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [np.float(num) for num in line.split(sep)]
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
def richness(h):
  r=sum([1 for j in h if j!=0])
  return(r)

def func(u):
  t=u[0]
  ind_ord_l=u[1]
  current_palette_l=u[2]
  season_l=u[3]
  field_l=u[4]
  n_survivors1=u[5]
  suff_txt =u[6]
  suff_png=u[7]
  step =4
  lenlof=63
  lenltf=73
  lenlo0=62
  lenlt0=72
  lenlo1=125
  lenlt1=145
  latis= np.linspace(5.e6/lenlo1, 5.8*1.e6-2*5.e6/lenlo1,lenlt0 )
  lonis = np.linspace(5.e6/lenlo1, 5*1.e6-2*5.e6/lenlo1, lenlo0)
  latis = np.concatenate( (latis, np.array( [5.8*1.e6 - 5.e6/lenlo1/2] ) ) )
  lonis = np.concatenate( (lonis, np.array( [5*1.e6 - 5.e6/lenlo1/2] ) ) )  
  def distance_bc(h):
    du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , obs_mat)
    return list(du)

  snap =np.zeros((len(lonisf), len(latisf)))
  obs_mat=load_matrix('species_matrices/spec_mat_'+str(t)+'_'+suff_txt, sep=' ')
  obs_mat=np.array(obs_mat)

  snap = map(np.argmax, obs_mat)
  snap=np.array(list(snap))
  B_mas=map(sum, obs_mat)
  B_mas=np.array(list(B_mas))
  S_mat=map(shannon, obs_mat)
  S_mat=np.array(list(S_mat))
  R_mat=map(richness, obs_mat)
  R_mat=np.array(list(R_mat))
  
  B_mass_mat=B_mas.reshape((lenltf,lenlof))
  Shan_mat=S_mat.reshape((lenltf,lenlof))
  snap1=snap.reshape((lenltf,lenlof))
  Ri_mat=R_mat.reshape((lenltf,lenlof))

  B_mass_mat = np.flipud(B_mass_mat)
  Shan_mat = np.flipud(Shan_mat)
  snap1 = np.flipud(snap1)
  Ri_mat = np.flipud(Ri_mat)

  B_mass_mat = np.flipud(B_mass_mat)
  Shan_mat = np.flipud(Shan_mat)
  snap1 = np.flipud(snap1)
  Ri_mat = np.flipud(Ri_mat)

  col_map=plt.get_cmap('viridis')
  fig,ax=plt.subplots(figsize=(9,10))
  ax.imshow(B_mass_mat, vmin=0, vmax=30)
  plt.title('Biomass (mmol/m2) time:'+str(t/step))
  fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=30), cmap=col_map), ax=ax)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('biomass/biomass_'+str(t/step)+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('cool')
  fig,ax=plt.subplots(figsize=(9,10))  
  ax.imshow(Shan_mat, vmin=0, vmax=8, cmap=col_map)
  plt.title('Shannon index time:'+str(t/step))
  fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=8), cmap=col_map), ax=ax)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('shannon/shannon_'+str(t/step)+'_'+suff_png)
  plt.close()

  col_map=plt.get_cmap('magma')
  fig,ax=plt.subplots(figsize=(9,10))
  ax.imshow(Ri_mat, vmin=0, vmax=n_survivors1, cmap=col_map)
  plt.title('Richness time:'+str(t/2))
  fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=n_survivors1),cmap=col_map), ax=ax)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.savefig('richness_im/richness_'+str(t/step)+'_'+suff_png)
  plt.close()
  bc_dist=map(distance_bc,  obs_mat)
  bc_dist=list(bc_dist)
  pca=PCA(n_components=3).fit(bc_dist)
  expl=pca.explained_variance_ratio_*100
  v=pca.transform(bc_dist)
  for i in range(3):
    lamdda=expl[i]/expl[0]
    v[:,i]=127.5*(1+lamdda*v[:,i]/max(abs(v[:,i])))
  h=[list(a) for a in v]
  values = list(ind_ord_l)
  colord = {cs:tuple(i*255 for i in current_palette_l[m]) for cs,m in enumerate(values)}
  c = np.array([[colord[int(v)] for v in row] for row in snap1], dtype='B')
  c1 = np.array([[[u for u in h[i]] for i in np.arange(0, len(latisf))*len(lonisf)+j] for j in range(len(lonisf))])
  c2 = c1.astype(int)
  c3 = np.transpose(c2, axes=(1,0,2))
  fig=plt.figure(figsize=(9,10))
  plt.imshow(c)
  plt.tight_layout(rect=[0,0.03,1,0.95])
  plt.title(str(t/step)+' days')  
  fig.savefig('im_seq/im_'+str(t/step)+'_'+suff_png)
  c3 = np.flipud(c3)
  fig=plt.figure(figsize=(9,10))
  plt.imshow(c3)
  plt.title(str(t/2)+' days')
  plt.tight_layout(rect=[0,0.03,1,0.95])
  fig.savefig('im_seq/im_pca_'+str(t/step)+'_'+suff_png)
  return B_mass_mat, Ri_mat, Shan_mat,  obs_mat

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
  year=int(sys.argv[13])
  st=4
  suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'.txt'
  suffix_pdf = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'.pdf'
  suffix_png= num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'.png'
  Nc = load_vector('Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Vs = load_vector('Vs_'+num_exp+'.txt', sep=' ')
  mumax = load_vector('mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Topt = load_vector('Topts_'+num_exp+'.txt', sep=' ')
  Topts_pos = list(np.linspace(1+273.15, 25+273.15, 10))
  Topts_pos = [round(To, 3) for To in Topts_pos]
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
  current_palette =sns.color_palette("Greens", n_sp)+ sns.color_palette("Blues", n_sp)+sns.color_palette("Reds", n_sp)+ sns.color_palette("Purples", n_sp)
  n_survivors_file = 'n_survivors_'+suffix_txt
  with open(n_survivors_file) as f:
        n_survivors = f.readlines()
  n_survivors=int(n_survivors[0])
  n_steps=str(sys.argv[14])
  n_steps0=str(sys.argv[15])
  print(n_steps)
  print(n_steps0)
  range_years = range(int(n_steps), int(n_steps0), 16)
  print(range_years)
  set_start_method("spawn")
  if len(range_years)>2:
    argus = [(i, ind_ord, current_palette, season, field, n_survivors, suffix_txt, suffix_png) for i in range_years]
    n_cores = int(sys.argv[16]) 
    print(n_cores)
    p=get_context("spawn").Pool(n_cores)
    with p as pool:
      results = pool.map(func, argus)
    p.close()
    lenlo=63
    lenlt=73
    latis = np.linspace(5.e6/lenlo/2, 5.8*1.e6-5.e6/lenlo/2,lenlt, dtype=np.float32)
    lonis = np.linspace(5.e6/lenlo/2, 5.e6-5.e6/lenlo/2,lenlo, dtype=np.float32)
      
    mean_B = np.zeros((lenlt,lenlo))
    mean_R = np.zeros((lenlt,lenlo))
    mean_S = np.zeros((lenlt,lenlo))
    mean_O = np.zeros((lenlt*lenlo,n_species_tot))
    N = len(results)
    for k in range(N):
      B = results[k][0]
      R = results[k][1]
      S = results[k][2]
      O = results[k][3]
      mean_B = np.add(mean_B,B)
      mean_R = np.add(mean_R,R)
      mean_S = np.add(mean_S,S)
      mean_O = np.add(mean_O,O)
    mean_O = mean_O/N
    mean_B = mean_B/N
    mean_R = mean_R/N
    mean_S = mean_S/N
    
    snap_O = map(np.argmax, mean_O)
    snap_O = np.array(list(snap_O))
    snap1_O= snap_O.reshape((lenlt,lenlo))
    snap1_O = np.flipud(snap1_O)
          
    
    def distance_bc_O(h):
      du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , mean_O)
      return list(du)
    bc_dist_O=map(distance_bc_O, mean_O)
    bc_dist_O=list(bc_dist_O)
    pca_O=PCA(n_components=3).fit(bc_dist_O)
    expl_O=pca_O.explained_variance_ratio_*100
    v_O=pca_O.transform(bc_dist_O)
    for i in range(3):
      v_O[:,i]=(v_O[:,i]-min(v_O[:,i]))*255*(expl_O[i]/expl_O[0])/(max(v_O[:,i])-min(v_O[:,i]))
    h_O=[list(a) for a in v_O]
    print(len(h_O))
    print(len(latis)*len(lonis))
    values_O = list(ind_ord)
    colord_O = {cs:tuple(i*255 for i in current_palette[m]) for cs,m in enumerate(values_O)}
    c_O = np.array([[colord_O[int(v)] for v in row] for row in snap1_O], dtype='B')
    c1_O = np.array([[[u for u in h_O[i]] for i in np.arange(0, lenlt)*lenlo+j] for j in range(lenlo)])
    c2_O = c1_O.astype(int)
    c3_O = np.transpose(c2_O, axes=(1,0,2))
    c3_O = np.flipud(c3_O)

    pp = PdfPages('im_mean_'+suffix_pdf)
    fig,ax=plt.subplots(figsize=(9,10))
    ax.imshow(c_O)
    plt.title('Mean dominant species')
    plt.tight_layout(rect=[0,0.03,1,0.95])
    pp.savefig()
    pp.close()
    
    pp = PdfPages('im_pca_mean_'+suffix_pdf)
    fig,ax=plt.subplots(figsize=(9,10))
    ax.imshow(c3_O)
    plt.title('Mean PCA')
    plt.tight_layout(rect=[0,0.03,1,0.95])
    pp.savefig()
    pp.close()

    mx_R=  np.max(mean_R)
    mi_R = np.min(mean_R)
    coexist_file = 'n_coexist_max_'+suffix_txt
    with open(coexist_file, 'w') as fl:
      fl.write(str(mx_R))
    col_map=plt.get_cmap('magma')
    pp = PdfPages('richness_mean_'+suffix_pdf)
    fig,ax=plt.subplots(figsize=(9,10))
    ax.imshow(mean_R, vmin=0, vmax=mx_R, cmap=col_map)
    plt.title('Mean Richness')
    fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_R),cmap=col_map), ax=ax)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    pp.savefig()
    pp.close()
  
    mx_B = np.max(mean_B)
    mi_B = np.min(mean_B)
    col_map=plt.get_cmap('viridis')
    pp = PdfPages('biomass_mean_'+suffix_pdf)
    fig,ax=plt.subplots(figsize=(9,10))
    ax.imshow(mean_B, vmin=0, vmax=mx_B)
    plt.title('Mean Biomass (mmol/m2)')
    fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_B), cmap=col_map), ax=ax)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    pp.savefig()
    pp.close()

    mx_S =  np.max(mean_S)
    mi_S = np.min(mean_S)
    col_map=plt.get_cmap('cool')
    pp = PdfPages('shannon_mean_'+suffix_pdf)
    fig,ax=plt.subplots(figsize=(9,10))
    ax.imshow(mean_S, vmin=0, vmax=mx_S, cmap=col_map)
    plt.title('Mean Shannon index')
    fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx_S), cmap=col_map), ax=ax)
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
    fi.close()
  
    write_matrix(mean_R, 'mean_Richness_'+suffix_txt, ' ')
    write_matrix(mean_B, 'mean_Biomass_'+suffix_txt, ' ')
    write_matrix(mean_S, 'mean_Shannon_'+suffix_txt, ' ')  
