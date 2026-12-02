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
import matplotlib.cm as cm
import sys
import random
from multiprocessing import Pool
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import ScalarFormatter

def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
def load_matrix(name, sep):
    with open(name, 'r') as f:
        l = [[float(num) for num in line.rstrip().split(sep)] for line in f]
        #l = [[float(num) for num in line.rstrip().split(sep)] for _, line in zip(range(1000), f)]
    f.close()
    return(l)
def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [float(num) for num in line.split(sep)]
    f.close()
    return(l)

def weighted_median(x, w):
    x = np.asarray(x)
    w = np.asarray(w)

    if x.shape != w.shape or x.size < 2:
        return np.nan

    mask = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x, w = x[mask], w[mask]

    idx = np.argsort(x)
    x, w = x[idx], w[idx]
    return x[np.searchsorted(np.cumsum(w), 0.5 * w.sum())]


def weighted_std(x, w):
    x = np.asarray(x)
    w = np.asarray(w)

    if x.shape != w.shape or x.size < 2:
        return np.nan

    mask = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x, w = x[mask], w[mask]

    mean = np.average(x, weights=w)
    return np.sqrt(np.average((x - mean)**2, weights=w))


def make_figure(mean_X, color_set, label, mi, mx):
    fig, ax = plt.subplots(figsize=(9, 10), dpi=100)

    #im = ax.pcolormesh(mean_X,cmap=color_set,shading='auto', vmin=mi, vmax=mx)
    ax.imshow(mean_X, cmap=color_set, vmin=mi, vmax=mx)
    #cbar = fig.colorbar(im, ax=ax)
    #cbar.set_label(label, fontsize=20)
    
    ax.set_xticks(seq_lon)
    ax.set_yticks(seq_lat)
    ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
    ax.set_yticklabels(y_label_list, fontsize=30)
    col_map=plt.get_cmap(color_set)
    cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=mi, vmax=mx), cmap=col_map), ax=ax)
    cbar.ax.tick_params(labelsize=15)
    formatter = ScalarFormatter(useMathText=True)
    formatter.set_powerlimits((0, 0))  # always scientific notation
    formatter.set_scientific(True)
    formatter.set_useOffset(False)
    cbar.ax.yaxis.set_major_formatter(formatter)
    plt.tight_layout(rect=[0,0.03,1,0.95])
    plt.title(label)

    return fig

def lagrangian_distance(lat, lon):
    dx = np.diff(lon)
    dy = np.diff(lat)

    return np.sum(np.hypot(dx, dy)) / 1000

def write_matrix(mat,name, sep):
    with open(name, 'w') as f:
        for i in range(mat.shape[0]):
            for j in range(mat.shape[1]):
                f.write(str(mat[i,j]))
                f.write(sep)
            f.write('\n')
    f.close()

def write_vector(mat,name, sep):
    with open(name, 'w') as f:
        for i in range(mat.shape[0]):
            f.write(str(mat[i]))
            f.write(sep)
            f.write('\n')
    f.close()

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
  vref=str(sys.argv[16])
  nytraj=str(sys.argv[17])
  init=str(sys.argv[18])
  offset=str(sys.argv[19])
  compute=str(sys.argv[20])

  st=24
  suff=num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+nytraj
  if init!='0.1':
      suff+='_init-'+init
  if offset!='0':
      suff+='_offset-'+offset

  suffix_txt = suff+'.txt'
  suffix_pdf = suff+'.pdf'
  
  seq_lat=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
  seq_lon=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]
  #seq_lat=[(4+i)*145/54 for i in np.linspace(0, 40, 5)]
  #seq_lon=[(2+i)*125/(62-10) for i in np.linspace(0, 40, 5)]
  x_label_list = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
  y_label_list = ['20°N', '30°N' ,'40°N', '50°N', '60°N']
  mumax = load_vector('mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Nc = load_vector('Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Topt = load_vector('Topts_'+num_exp+'.txt', sep=' ')
  ind_ord=[]
  Nc_ord = []
  Topt_ord = []
  n_sp=int(n_spe)
  for i in range(4):
    s=np.argsort(mumax[i*n_sp:i*n_sp+n_sp])+i*n_sp
    ind_ord=ind_ord+list(s)
    Nc_ord = Nc_ord+[Nc[j] for j in s]
    Topt_ord = Topt_ord + [Topt[j]-273.15 for j in s]

  rand_parts = range(1000)
  
  if compute=='1':
    follow_part_lat=load_matrix('follow_part_lat_'+suffix_txt, sep=' ')
    follow_part_lon=load_matrix('follow_part_lon_'+suffix_txt, sep=' ')
    follow_part_sp=load_matrix('follow_part_sp_'+suffix_txt, sep=' ')
    follow_part_pid=load_matrix('follow_part_pid_'+suffix_txt, sep=' ')
    follow_part_T=load_matrix('follow_part_T_'+suffix_txt, sep=' ')
    follow_part_L=load_matrix('follow_part_L_'+suffix_txt, sep=' ')
    follow_part_N=load_matrix('follow_part_N_'+suffix_txt, sep=' ')
    follow_part_ke=load_matrix('follow_part_ke_'+suffix_txt, sep=' ')
    follow_part_month=load_matrix('follow_part_month_'+suffix_txt, sep=' ')

    print(len(follow_part_lat))

    greens=sns.color_palette("Greens", round(n_sp/(0.75)))
    blues=sns.color_palette("Blues", round(n_sp/(0.75)))
    reds=sns.color_palette("Reds", round(n_sp/(0.75)))
    purples=sns.color_palette("Purples", round(n_sp/(0.75)))
    #current_palette =sns.color_palette("Greens", n_sp)+ sns.color_palette("Blues", n_sp)+sns.color_palette("Reds", n_sp)+ sns.color_palette("Purples", n_sp)
    current_palette = greens[(len(greens)-1-n_sp):(len(greens)-1)] + blues[(len(greens)-1-n_sp):(len(greens)-1)] + reds[(len(greens)-1-n_sp):(len(greens)-1)] + purples[(len(greens)-1-n_sp):(len(greens)-1)]

    n_grid=145*125
    Temp_field=np.zeros((n_grid,365))
    Nut_field=np.zeros((n_grid,365))
    Rad_field=np.zeros((n_grid,365))
    Euler_death_field=np.zeros((n_grid,364))
    suff_euler=num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_0_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_'+'vref'+vref+'_0'+'_euler'
    for j in range(365):
        Ti=load_vector('../Temperature/Temp_field_na2_woa18/Temp_field_na2_woa18_'+str(j)+'.txt', ' ')
        Temp_field[:,j]=Ti

        Nut=load_vector('../Nutrients/Nutrients'+nut_field+'_woa18/Nut_field'+nut_field+'_woa18_'+str(j)+'.txt', ' ')
        Nut_field[:,j]=Nut

        Ri=load_vector('../Radiations/Rad_field_na_season1year/Rad_field_na_season1year_'+str(j)+'.txt', ' ')
        #Ri=np.array(Ri).reshape((145, 125), order='F')
        Rad_field[:,j]=Ri

        if j<364:
            Deaths_eul=load_matrix('../simulations_euler_3/death_matrices/death_mat_'+str(j)+'_'+suff_euler+'.txt', ' ')
            Deaths_eul=np.array(Deaths_eul)
            Deaths_eul=Deaths_eul.reshape(n_grid)
            Euler_death_field[:,j]=Deaths_eul

    month_start = np.array([0, 31, 59, 90, 120, 151,181, 212, 243, 273, 304, 334])
    Euler_death_field_mean=np.nanmean(Euler_death_field, axis=1)
    adict = {}
    for i, start in enumerate(month_start):
        end = month_start[i + 1] if i + 1 < len(month_start) else 364
        adict[i] = np.nanmean(Euler_death_field[:, start:end], axis=1)

    tscale=90

    nparts=len(follow_part_lat)

    dict_deltaT = {i: [] for i in range(n_grid)}
    dict_deltaN = {i: [] for i in range(n_grid)}
    dict_deltaT_opt = {i: [] for i in range(n_grid)}
    dict_deltaN_opt = {i: [] for i in range(n_grid)}
    dict_deltaL = {i: [] for i in range(n_grid)}
    dict_divs= {i: [] for i in range(n_grid)}
    dict_divs_o={i: [] for i in range(n_grid)}
    dict_n_parts={i: 0 for i in range(n_grid)}
    dict_dists={i: [] for i in range(n_grid)}
    dict_dists_o={i: [] for i in range(n_grid)}


    dict_deltaT_all = {i: [] for i in range(n_grid)}
    dict_deltaN_all = {i: [] for i in range(n_grid)}
    dict_deltaT_opt_all = {i: [] for i in range(n_grid)}
    dict_deltaN_opt_all = {i: [] for i in range(n_grid)}
    dict_deltaL_all = {i: [] for i in range(n_grid)}
    dict_divs_all= {i: [] for i in range(n_grid)}
    dict_divs_o_all={i: [] for i in range(n_grid)}
    dict_n_parts_all={i: 0 for i in range(n_grid)}
    dict_dists_all={i: [] for i in range(n_grid)}
    dict_dists_o_all={i: [] for i in range(n_grid)}

    dict_m_deltaT = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaN = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaT_opt = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaN_opt = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaL = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_divs= {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_divs_o = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_n_parts={m:{i: 0 for i in range(n_grid)} for m in range(12)}
    dict_m_dists={m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_dists_o={m:{i: [] for i in range(n_grid)} for m in range(12)}


    dict_m_deltaT_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaN_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaT_opt_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaN_opt_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_deltaL_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_divs_all= {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_divs_o_all = {m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_n_parts_all={m:{i: 0 for i in range(n_grid)} for m in range(12)}
    dict_m_dists_all={m:{i: [] for i in range(n_grid)} for m in range(12)}
    dict_m_dists_o_all={m:{i: [] for i in range(n_grid)} for m in range(12)}

    dists=[]
    dists0=[]
    divs=[]
    divs0=[]

    c=0
    days_surv=[]
    days_surv_dict={i: [] for i in range(n_grid)}
    days_surv_dict_o={i: [] for i in range(n_grid)}
    days_surv_m={i: [] for i in range(n_grid)}
    days_surv_m_dict={m:{i: [] for i in range(n_grid)} for m in range(12)}
    days_surv_m_dict_o={m:{i: [] for i in range(n_grid)} for m in range(12)}
    for n in range(nparts):
        days_surv.append(len(follow_part_T[n]))
        ds=len(follow_part_T[n])
        sp=follow_part_sp[n][0]
        To=Topt[int(sp)]-273.15
        Nco=Nc[int(sp)]
        if ds>1:
            lagr_dist0=lagrangian_distance(follow_part_lat[n], follow_part_lon[n])
            dists0.append(lagr_dist0)
            unique_pids0 = len(np.unique(follow_part_pid[n]))
            divs0.append(unique_pids0-1)
            start_month = int(follow_part_month[n][0])
            days_surv_m[start_month].append(days_surv)
        

            ke_ori=int(follow_part_ke[n][0])
            ke_fin=int(follow_part_ke[n][-1])

            days_surv_dict[ke_fin].append(ds)
            days_surv_dict_o[ke_ori].append(ds)

            days_surv_m_dict[start_month][ke_fin].append(ds)
            days_surv_m_dict_o[start_month][ke_ori].append(ds)

            mean_T = np.mean(follow_part_T[n])
            mean_N = np.mean(follow_part_N[n])
            mean_L = np.mean(follow_part_L[n])

            mean_dT = np.nanmean(np.array(follow_part_T[n])-To)
            mean_dN = np.nanmean(np.log10(np.array(follow_part_N[n]))-np.log10(2*Nco))
        
            i1_eul = month_start[start_month]
            i2_eul = (i1_eul + ds) % 365

            if i2_eul<i1_eul:
                mean_T_eul = np.mean(np.concatenate([Temp_field[ke_fin, i1_eul:],Temp_field[ke_fin, :i2_eul]]))
                mean_N_eul = np.mean(np.concatenate([Nut_field[ke_fin, i1_eul:],Nut_field[ke_fin, :i2_eul]]))
                mean_L_eul = np.mean(np.concatenate([Rad_field[ke_fin, i1_eul:],Rad_field[ke_fin, :i2_eul]]))
            else:
                mean_T_eul=np.mean(Temp_field[ke_fin, i1_eul:i2_eul])
                mean_N_eul=np.mean(Nut_field[ke_fin, i1_eul:i2_eul])
                mean_L_eul=np.mean(Rad_field[ke_fin, i1_eul:i2_eul])

            dict_deltaT_all[ke_fin].append(mean_T-mean_T_eul)
            dict_deltaN_all[ke_fin].append(mean_N-mean_N_eul)
            dict_deltaT_opt_all[ke_fin].append(mean_dT)
            dict_deltaN_opt_all[ke_fin].append(mean_dN)
            dict_deltaL_all[ke_fin].append(mean_L-mean_L_eul)
            dict_divs_all[ke_fin].append(unique_pids0-1)
            dict_divs_o_all[ke_ori].append(unique_pids0-1)
            dict_dists_all[ke_fin].append(lagr_dist0)
            dict_dists_o_all[ke_ori].append(lagr_dist0)
            dict_n_parts_all[ke_fin]+=1

            dict_m_deltaT_all[start_month][ke_fin].append(mean_T-mean_T_eul)
            dict_m_deltaN_all[start_month][ke_fin].append(mean_N-mean_N_eul)
            dict_m_deltaL_all[start_month][ke_fin].append(mean_L-mean_L_eul)
            dict_m_divs_all[start_month][ke_fin].append(unique_pids0-1)
            dict_m_divs_o_all[start_month][ke_ori].append(unique_pids0-1)
            dict_m_dists_all[start_month][ke_fin].append(lagr_dist0)
            dict_m_dists_o_all[start_month][ke_ori].append(lagr_dist0)
            dict_m_n_parts_all[start_month][ke_fin]+=1

        for i in range(11):
            month = (start_month + i) % 12
        #print(start_month, type(start_month), flush=True)
        #print(month, type(month), flush=True)
        # number of days from trajectory start to the start of this month
            offset = (month_start[month] - month_start[start_month]) % 365

            if len(follow_part_lat[n]) >= offset + tscale:
        #if len(follow_part_lat[n])>=tscale+i*30+i:
            #print(n) 
            #value_T = follow_part_T[n][0]
            #value_L = follow_part_L[n][0]
            #value_N = follow_part_N[n][0]

            #mask = (np.isclose(Temp_field, value_T) & np.isclose(Rad_field, value_L) & np.isclose(Nut_field, value_N))

            #idx = np.argwhere(mask)
            #days = idx[:, 1]

            #days_in_month = np.array([31, 28, 31, 30, 31, 30,31, 31, 30, 31, 30, 31])

            #months = np.searchsorted(np.cumsum(days_in_month), days)

            #if len(np.unique(months)) > 1:
            #    print("WARNING: several months!")
            #    print(days)
            #    print(months)
#
 #           month = months[0]
            #print(month, flush=True)
            #value_T = follow_part_T[n][0]
            #value_L = follow_part_L[n][0]
            #value_N = follow_part_N[n][0]

            # Start with temperature matches
            #idx = np.argwhere(Temp_field == value_T)

            # Keep only matches with the same light
            #idx = idx[Rad_field[idx[:, 0], idx[:, 1]] == value_L]

            # Keep only matches with the same nutrient
            #idx = idx[Nut_field[idx[:, 0], idx[:, 1]] == value_N]

            #days = idx[:, 1]

            #days_in_month = np.array([31, 28, 31, 30, 31, 30,31, 31, 30, 31, 30, 31])

            #month = np.searchsorted(np.cumsum(days_in_month), days)

            #if len(month) > 1:
            #    print('still several matches')
            #    print('days:', days)
            #    print('months:', month)
            #    month=month[0]
            #else:
            #    month=month[0]

            #value=follow_part_T[n][0]
            #idx = np.argwhere(Temp_field == value)
            # Second index = day of year
            #days = idx[:, 1]
            #days_in_month = np.array([31, 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31])
            #month = np.searchsorted(np.cumsum(days_in_month), days)
            
            #if len(month)>1:
            #    print('several month')
            #    print(days)

                start = offset
                end = offset + tscale

                mean_T = np.mean(follow_part_T[n][start:end])
                mean_N = np.mean(follow_part_N[n][start:end])
                mean_L = np.mean(follow_part_L[n][start:end])
                
                mean_dT = np.nanmean(np.array(follow_part_T[n][start:end])-To)
                mean_dN = np.nanmean(np.log10(np.array(follow_part_N[n][start:end]))-np.log10(2*Nco))

                unique_pids = len(np.unique(follow_part_pid[n][start:end]))
            #mean_T=np.mean(follow_part_T[n][(i*tscale):((i+1)*tscale)])
            #mean_N=np.mean(follow_part_N[n][(i*tscale):((i+1)*tscale)])
            #mean_L=np.mean(follow_part_L[n][(i*tscale):((i+1)*tscale)])
            #unique_pids=len(np.unique(follow_part_pid[n][(i*tscale):((i+1)*tscale)]))
            
            #lagr_dist=lagrangian_distance(follow_part_lat[n][(i*tscale):((i+1)*tscale)], follow_part_lon[n][(i*tscale):((i+1)*tscale)])

                lagr_dist = lagrangian_distance(follow_part_lat[n][start:end],follow_part_lon[n][start:end])
            
                ke_ori=int(follow_part_ke[n][0])
                ke_fin=int(follow_part_ke[n][end-1])
                ke_fin_d=int(follow_part_ke[n][-1])
            #print(ke_fin)
            #print(i*tscale)
            #print(((i+1)*tscale))
            #month_start = np.concatenate(([0], np.cumsum(days_in_month)[:-1]))            
            
            
            #month_start = np.array([0, 31, 59, 90, 120, 151,181, 212, 243, 273, 304, 334])

            #month = (follow_part_month[n] + i) % 12

                i1_eul = month_start[month]
                i2_eul = (i1_eul + tscale) % 365

            #i1_eul = (month_start[month] + i * tscale) % 365
            #i2_eul = (month_start[month] + (i + 1) * tscale) % 365
            
                if i2_eul<i1_eul:
                    mean_T_eul = np.mean(np.concatenate([Temp_field[ke_fin, i1_eul:],Temp_field[ke_fin, :i2_eul]]))
                    mean_N_eul = np.mean(np.concatenate([Nut_field[ke_fin, i1_eul:],Nut_field[ke_fin, :i2_eul]]))
                    mean_L_eul = np.mean(np.concatenate([Rad_field[ke_fin, i1_eul:],Rad_field[ke_fin, :i2_eul]]))
                else:
                    mean_T_eul=np.mean(Temp_field[ke_fin, i1_eul:i2_eul])
                    mean_N_eul=np.mean(Nut_field[ke_fin, i1_eul:i2_eul])
                    mean_L_eul=np.mean(Rad_field[ke_fin, i1_eul:i2_eul])

                if np.isnan(mean_T-mean_T_eul):
                    print(mean_T)
                    print(mean_T_eul)
                    print(follow_part_T[n][(i*tscale):((i+1)*tscale)])
                    if i2_eul<i1_eul:
                        print(np.concatenate([Temp_field[ke_fin, i1_eul:],Temp_field[ke_fin, :i2_eul]]))
                    else:
                        print(Temp_field[ke_fin, i1_eul:i2_eul])
                    print('')
            #    print((i*tscale)
            #    print(' ')
                dict_deltaT[ke_fin].append(mean_T-mean_T_eul)
                dict_deltaN[ke_fin].append(mean_N-mean_N_eul)
                dict_deltaL[ke_fin].append(mean_L-mean_L_eul)
                dict_deltaT_opt[ke_fin].append(mean_dT)
                dict_deltaN_opt[ke_fin].append(mean_dN)
                dict_divs[ke_fin].append(unique_pids-1)
                dict_divs_o[ke_ori].append(unique_pids-1)
                dict_dists[ke_fin].append(lagr_dist)
                dict_dists_o[ke_ori].append(lagr_dist)
                if month==start_month:
                    dict_n_parts[ke_fin_d]+=1

                dict_m_deltaT[month][ke_fin].append(mean_T-mean_T_eul)
                dict_m_deltaN[month][ke_fin].append(mean_N-mean_N_eul)
                dict_m_deltaL[month][ke_fin].append(mean_L-mean_L_eul)
                dict_m_deltaT_opt[month][ke_fin].append(mean_dT)
                dict_m_deltaN_opt[month][ke_fin].append(mean_dN)
                dict_m_divs[month][ke_fin].append(unique_pids-1)
                dict_m_divs_o[month][ke_ori].append(unique_pids-1)
                dict_m_dists[month][ke_fin].append(lagr_dist)
                dict_m_dists_o[month][ke_ori].append(lagr_dist)
                if month==start_month:
                    dict_m_n_parts[month][ke_fin_d]+=1
            
                dists.append(lagr_dist)
                divs.append(unique_pids-1)
                c+=1
    # Grid dimensions
    ny = 125
    nx = 145

    print('n part')
    print(c)

    print('max surv (days)')
    print(max(days_surv))
    # Average all trajectory/window values ending at each grid cell
    median_deltaT = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaN = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaL = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaT_opt = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaN_opt = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaT_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaN_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaL_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaT_opt_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_deltaN_opt_all = [np.full(n_grid, np.nan) for i in range(13)]
    
    median_divs = [np.full(n_grid, np.nan) for i in range(13)]
    median_divs_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_divs_o = [np.full(n_grid, np.nan) for i in range(13)]
    median_divs_o_all = [np.full(n_grid, np.nan) for i in range(13)]
    sum_divs = [np.full(n_grid, np.nan) for i in range(13)]
    sum_divs_all= [np.full(n_grid, np.nan) for i in range(13)]
    sum_divs_o = [np.full(n_grid, np.nan) for i in range(13)]
    sum_divs_o_all = [np.full(n_grid, np.nan) for i in range(13)]
    median_dists= [np.full(n_grid, np.nan) for i in range(13)]
    median_dists_all =[np.full(n_grid, np.nan) for i in range(13)]
    median_dists_o=[np.full(n_grid, np.nan) for i in range(13)]
    median_dists_o_all=[np.full(n_grid, np.nan) for i in range(13)]
    sum_dists =[np.full(n_grid, np.nan) for i in range(13)]
    sum_dists_all=[np.full(n_grid, np.nan) for i in range(13)]
    sum_dists_o = [np.full(n_grid, np.nan) for i in range(13)]
    sum_dists_o_all = [np.full(n_grid, np.nan) for i in range(13)]
    
    sd_deltaT = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaN = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaL = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaT_opt = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaN_opt = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaT_all = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaN_all = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaL_all = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaT_opt_all = [np.full(n_grid, np.nan) for i in range(13)]
    sd_deltaN_opt_all = [np.full(n_grid, np.nan) for i in range(13)]

    sd_divs = [np.full(n_grid, np.nan) for i in range(13)]
    sd_divs_all= [np.full(n_grid, np.nan) for i in range(13)]
    sd_divs_o = [np.full(n_grid, np.nan) for i in range(13)]
    sd_divs_o_all = [np.full(n_grid, np.nan) for i in range(13)]
    sd_dists= [np.full(n_grid, np.nan) for i in range(13)]
    sd_dists_all=[np.full(n_grid, np.nan) for i in range(13)]
    sd_dists_o= [np.full(n_grid, np.nan) for i in range(13)]
    sd_dists_o_all= [np.full(n_grid, np.nan) for i in range(13)]
    
    n_parts=[np.full(n_grid, np.nan) for i in range(13)]
    n_deaths_euler=[np.full(n_grid, np.nan) for i in range(13)]
    delta_deaths=[np.full(n_grid, np.nan) for i in range(13)]
    delta_deaths_perc=[np.full(n_grid, np.nan) for i in range(13)]
    
    n_parts_all=[np.full(n_grid, np.nan) for i in range(13)]
    n_deaths_euler_all=[np.full(n_grid, np.nan) for i in range(13)]
    delta_deaths_all=[np.full(n_grid, np.nan) for i in range(13)]
    delta_deaths_perc_all=[np.full(n_grid, np.nan) for i in range(13)]

    sum_dict_n_parts=0
    sums_dict_n_parts=[0 for i in range(12)]
    sum_adicts=[0 for i in range(12)]
    sum_Euler_death_field_mean=0

    sum_dict_n_parts_all=0
    sums_dict_n_parts_all=[0 for i in range(12)]

    for k in range(n_grid):
        sum_dict_n_parts+=dict_n_parts[k]
        sum_Euler_death_field_mean+=Euler_death_field_mean[k]

        sum_dict_n_parts_all+=dict_n_parts_all[k]
        for l in range(12):
            sums_dict_n_parts[l]+=dict_m_n_parts[l][k]
            sum_adicts[l]+=adict[l][k]

            sums_dict_n_parts_all[l]+=dict_m_n_parts_all[l][k]

    for k in range(n_grid):
        if len(dict_deltaT[k]) > 0:
            median_deltaT[0][k] = np.median(dict_deltaT[k])
            sd_deltaT[0][k] = np.std(dict_deltaT[k])
            
            median_deltaT_all[0][k] = weighted_median(dict_deltaT_all[k], days_surv_dict[k])
            sd_deltaT_all[0][k] = weighted_std(dict_deltaT_all[k], days_surv_dict[k])
            
            median_deltaT_opt[0][k] = np.median(dict_deltaT_opt[k])
            sd_deltaT_opt[0][k] = np.std(dict_deltaT_opt[k])

            median_deltaT_opt_all[0][k] = weighted_median(dict_deltaT_opt_all[k], days_surv_dict[k])
            sd_deltaT_opt_all[0][k] = weighted_std(dict_deltaT_opt_all[k], days_surv_dict[k])
            for l in range(12):
                median_deltaT[l+1][k]=np.median(dict_m_deltaT[l][k])
                sd_deltaT[l+1][k] = np.std(dict_m_deltaT[l][k])

                median_deltaT_all[l+1][k] = weighted_median(dict_m_deltaT_all[l][k], days_surv_dict[k])
                sd_deltaT_all[l+1][k] = weighted_std(dict_m_deltaT_all[l][k], days_surv_dict[k])

                median_deltaT_opt[l+1][k]=np.median(dict_m_deltaT_opt[l][k])
                sd_deltaT_opt[l+1][k] = np.std(dict_m_deltaT_opt[l][k])

                median_deltaT_opt_all[l+1][k] = weighted_median(dict_m_deltaT_opt_all[l][k], days_surv_dict[k])
                sd_deltaT_opt_all[l+1][k] = weighted_std(dict_m_deltaT_opt_all[l][k], days_surv_dict[k])

        if len(dict_deltaN[k]) > 0:
            median_deltaN[0][k] = np.median(dict_deltaN[k])
            sd_deltaN[0][k] = np.std(dict_deltaN[k])

            median_deltaN_all[0][k] = weighted_median(dict_deltaN_all[k], days_surv_dict[k])
            sd_deltaN_all[0][k] = weighted_std(dict_deltaN_all[k], days_surv_dict[k])
            
            median_deltaN_opt[0][k] = np.median(dict_deltaN_opt[k])
            sd_deltaN_opt[0][k] = np.std(dict_deltaN_opt[k])

            median_deltaN_opt_all[0][k] = weighted_median(dict_deltaN_opt_all[k], days_surv_dict[k])
            sd_deltaN_opt_all[0][k] = weighted_std(dict_deltaN_opt_all[k], days_surv_dict[k])
            for l in range(12):
                median_deltaN[l+1][k]=np.median(dict_m_deltaN[l][k])
                sd_deltaN[l+1][k] = np.std(dict_m_deltaN[l][k])

                median_deltaN_all[l+1][k] = weighted_median(dict_m_deltaN_all[l][k], days_surv_dict[k])
                sd_deltaN_all[l+1][k] = weighted_std(dict_m_deltaN_all[l][k], days_surv_dict[k])

                median_deltaN_opt[l+1][k]=np.median(dict_m_deltaN_opt[l][k])
                sd_deltaN_opt[l+1][k] = np.std(dict_m_deltaN_opt[l][k])

                median_deltaN_opt_all[l+1][k] = weighted_median(dict_m_deltaN_opt_all[l][k], days_surv_dict[k])
                sd_deltaN_opt_all[l+1][k] = weighted_std(dict_m_deltaN_opt_all[l][k], days_surv_dict[k])

        if len(dict_deltaL[k]) > 0:
            median_deltaL[0][k] = np.median(dict_deltaL[k])
            sd_deltaL[0][k] = np.std(dict_deltaL[k])

            median_deltaL_all[0][k] = weighted_median(dict_deltaL_all[k], days_surv_dict[k])
            sd_deltaL_all[0][k] = weighted_std(dict_deltaL_all[k], days_surv_dict[k])
            for l in range(12):
                median_deltaL[l+1][k]=np.median(dict_m_deltaL[l][k])
                sd_deltaL[l+1][k] = np.std(dict_m_deltaL[l][k])

                median_deltaL_all[l+1][k] = weighted_median(dict_m_deltaL_all[l][k], days_surv_dict[k])
                sd_deltaL_all[l+1][k] = weighted_std(dict_m_deltaL_all[l][k], days_surv_dict[k])
        
        if len(dict_divs[k]) > 0:
            median_divs[0][k] = np.median(dict_divs[k])
            sd_divs[0][k] = np.std(dict_divs[k])
            sum_divs[0][k] = np.sum(dict_divs[k])

            median_divs_all[0][k] = weighted_median(dict_divs_all[k], days_surv_dict[k])
            sd_divs_all[0][k] = weighted_std(dict_divs_all[k], days_surv_dict[k])
            sum_divs_all[0][k] = np.sum(dict_divs_all[k])

            median_divs_o[0][k] = np.median(dict_divs_o[k])
            sd_divs_o[0][k] = np.std(dict_divs_o[k])
            sum_divs_o[0][k] = np.sum(dict_divs_o[k])

            median_divs_o_all[0][k] = weighted_median(dict_divs_o_all[k], days_surv_dict_o[k])
            sd_divs_o_all[0][k] = weighted_std(dict_divs_o_all[k], days_surv_dict_o[k])
            sum_divs_o_all[0][k] = np.sum(dict_divs_o_all[k])
            for l in range(12):
                median_divs[l+1][k]=np.median(dict_m_divs[l][k])
                sd_divs[l+1][k] = np.std(dict_m_divs[l][k])
                sum_divs[l+1][k] = np.sum(dict_m_divs[l][k])

                median_divs_all[l+1][k]=weighted_median(dict_m_divs_all[l][k], days_surv_m_dict[l][k])
                sd_divs_all[l+1][k] = weighted_std(dict_m_divs_all[l][k], days_surv_m_dict[l][k])
                sum_divs_all[l+1][k] = np.sum(dict_m_divs_all[l][k])

                median_divs_o[l+1][k]=np.median(dict_m_divs_o[l][k])
                sd_divs_o[l+1][k] = np.std(dict_m_divs_o[l][k])
                sum_divs_o[l+1][k] = np.sum(dict_m_divs_o[l][k])

                median_divs_o_all[l+1][k]=weighted_median(dict_m_divs_o_all[l][k], days_surv_m_dict_o[l][k])
                sd_divs_o_all[l+1][k] = weighted_std(dict_m_divs_o_all[l][k], days_surv_m_dict_o[l][k])
                sum_divs_o_all[l+1][k] = np.sum(dict_m_divs_o_all[l][k])

        if len(dict_dists[k]) > 0:
            median_dists[0][k] = np.median(dict_dists[k])
            sd_dists[0][k] = np.std(dict_dists[k])
            sum_dists[0][k] = np.sum(dict_dists[k])

            median_dists_all[0][k] = np.median(dict_dists_all[k])
            sd_dists_all[0][k] = np.std(dict_dists_all[k])
            sum_dists_all[0][k] = np.sum(dict_dists_all[k])
            
            median_dists_o[0][k] = np.median(dict_dists_o[k])
            sd_dists_o[0][k] = np.std(dict_dists_o[k])
            sum_dists_o[0][k] = np.sum(dict_dists_o[k])

            median_dists_o_all[0][k] = np.median(dict_dists_o_all[k])
            sd_dists_o_all[0][k] = np.std(dict_dists_o_all[k])
            sum_dists_o_all[0][k] = np.sum(dict_dists_o_all[k])
            for l in range(12):
                median_dists[l+1][k]=np.median(dict_m_dists[l][k])
                sd_dists[l+1][k] = np.std(dict_m_dists[l][k])
                sum_dists[l+1][k] = np.sum(dict_m_dists[l][k])

                median_dists_all[l+1][k]=np.median(dict_m_dists_all[l][k])
                sd_dists_all[l+1][k] = np.std(dict_m_dists_all[l][k])
                sum_dists_all[l+1][k] = np.sum(dict_m_dists_all[l][k])
      
                median_dists_o[l+1][k]=np.median(dict_m_dists_o[l][k])
                sd_dists_o[l+1][k] = np.std(dict_m_dists_o[l][k])
                sum_dists_o[l+1][k] = np.sum(dict_m_dists_o[l][k])

                median_dists_o_all[l+1][k]=np.median(dict_m_dists_o_all[l][k])
                sd_dists_o_all[l+1][k] = np.std(dict_m_dists_o_all[l][k])
                sum_dists_o_all[l+1][k] = np.sum(dict_m_dists_o_all[l][k])

        if dict_n_parts[k] > 0:
            n_parts[0][k] = dict_n_parts[k]
            n_deaths_euler[0][k] = Euler_death_field_mean[k]
            delta_deaths[0][k] = dict_n_parts[k]-Euler_death_field_mean[k]
            delta_deaths_perc[0][k] = dict_n_parts[k]/sum_dict_n_parts-Euler_death_field_mean[k]/sum_Euler_death_field_mean
            
            n_parts_all[0][k] = dict_n_parts_all[k]
            delta_deaths_all[0][k] = dict_n_parts_all[k]-Euler_death_field_mean[k]
            delta_deaths_perc_all[0][k] = dict_n_parts_all[k]/sum_dict_n_parts_all-Euler_death_field_mean[k]/sum_Euler_death_field_mean
            for l in range(12):
                n_parts[l+1][k]=dict_m_n_parts[l][k]
                n_deaths_euler[l+1][k]=adict[l][k]
                delta_deaths[l+1][k]=dict_m_n_parts[l][k]-adict[l][k]
                if sums_dict_n_parts[l]>0 and sum_adicts[l]>0:
                    delta_deaths_perc[l+1][k]=dict_m_n_parts[l][k]/sums_dict_n_parts[l]-adict[l][k]/sum_adicts[l]

                n_parts_all[l+1][k]=dict_m_n_parts_all[l][k]
                #n_deaths_euler[l+1][k]=adict_all[l][k]
                delta_deaths_all[l+1][k]=dict_m_n_parts_all[l][k]-adict[l][k]
                if sums_dict_n_parts_all[l]>0 and sum_adicts[l]>0:
                    delta_deaths_perc_all[l+1][k]=dict_m_n_parts_all[l][k]/sums_dict_n_parts_all[l]-adict[l][k]/sum_adicts[l]
  # Reshape to spatial grid
  months_names=['all_year', 'January', 'February', 'March', 'April', 'May', 'June', 'July', 'August', 'September', 'October', 'November', 'December']
  with PdfPages("lagrangian_variability_"+suff+".pdf") as pdf:
      for l in range(13):
        if compute=='1':
            median_deltaT0 = np.transpose(median_deltaT[l].reshape(ny, nx))
            median_deltaT0=np.flipud(median_deltaT0)
            write_matrix(median_deltaT0, 'lagr_data/median_deltaT_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            median_deltaN0 = np.transpose(median_deltaN[l].reshape(ny, nx))
            median_deltaN0=np.flipud(median_deltaN0)
            write_matrix(median_deltaN0, 'lagr_data/median_deltaN_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            median_deltaL0 = np.transpose(median_deltaL[l].reshape(ny, nx))
            median_deltaL0=np.flipud(median_deltaL0)
            write_matrix(median_deltaL0, 'lagr_data/median_deltaL_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            median_deltaT0_opt = np.transpose(median_deltaT_opt[l].reshape(ny, nx))
            median_deltaT0_opt=np.flipud(median_deltaT0_opt)
            write_matrix(median_deltaT0_opt, 'lagr_data/median_deltaT_opt_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaN0_opt = np.transpose(median_deltaN_opt[l].reshape(ny, nx))
            median_deltaN0_opt=np.flipud(median_deltaN0_opt)
            write_matrix(median_deltaN0_opt, 'lagr_data/median_deltaN_opt_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaT0_all = np.transpose(median_deltaT_all[l].reshape(ny, nx))
            median_deltaT0_all=np.flipud(median_deltaT0_all)
            write_matrix(median_deltaT0_all, 'lagr_data/median_deltaT_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaN0_all = np.transpose(median_deltaN_all[l].reshape(ny, nx))
            median_deltaN0_all=np.flipud(median_deltaN0_all)
            write_matrix(median_deltaN0_all, 'lagr_data/median_deltaN_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaL0_all = np.transpose(median_deltaL_all[l].reshape(ny, nx))
            median_deltaL0_all=np.flipud(median_deltaL0_all)
            write_matrix(median_deltaL0_all, 'lagr_data/median_deltaL_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            
            median_deltaT0_opt_all = np.transpose(median_deltaT_opt_all[l].reshape(ny, nx))
            median_deltaT0_opt_all=np.flipud(median_deltaT0_opt_all)
            write_matrix(median_deltaT0_opt_all, 'lagr_data/median_deltaT_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaN0_opt_all = np.transpose(median_deltaN_opt_all[l].reshape(ny, nx))
            median_deltaN0_opt_all=np.flipud(median_deltaN0_opt_all)
            write_matrix(median_deltaN0_opt_all, 'lagr_data/median_deltaN_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_divs0 = np.transpose(median_divs[l].reshape(ny, nx))
            median_divs0=np.flipud(median_divs0)
            write_matrix(median_divs0, 'lagr_data/median_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            median_divs0_all = np.transpose(median_divs_all[l].reshape(ny, nx))
            median_divs0_all=np.flipud(median_divs0_all)
            write_matrix(median_divs0_all, 'lagr_data/median_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')
                
            median_divs0_o = np.transpose(median_divs_o[l].reshape(ny, nx))
            median_divs0_o=np.flipud(median_divs0_o)
            write_matrix(median_divs0_o, 'lagr_data/median_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_divs0_o_all = np.transpose(median_divs_o_all[l].reshape(ny, nx))
            median_divs0_o_all=np.flipud(median_divs0_o_all)
            write_matrix(median_divs0_o_all, 'lagr_data/median_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_divs0 = np.transpose(sum_divs[l].reshape(ny, nx))
            sum_divs0=np.flipud(sum_divs0)
            write_matrix(sum_divs0, 'lagr_data/sum_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
            
            sum_divs0_all = np.transpose(sum_divs_all[l].reshape(ny, nx))
            sum_divs0_all=np.flipud(sum_divs0_all)
            write_matrix(sum_divs0_all, 'lagr_data/sum_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_divs0_o = np.transpose(sum_divs_o[l].reshape(ny, nx))
            sum_divs0_o=np.flipud(sum_divs0_o)
            write_matrix(sum_divs0_o, 'lagr_data/sum_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_divs0_o_all = np.transpose(sum_divs_o_all[l].reshape(ny, nx))
            sum_divs0_o_all=np.flipud(sum_divs0_o_all)
            write_matrix(sum_divs0_o, 'lagr_data/sum_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_dists0 = np.transpose(median_dists[l].reshape(ny, nx))
            median_dists0=np.flipud(median_dists0)
            write_matrix(median_dists0, 'lagr_data/median_dists_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            median_dists0_all = np.transpose(median_dists_all[l].reshape(ny, nx))
            median_dists0_all=np.flipud(median_dists0_all)
            write_matrix(median_dists0_all, 'lagr_data/median_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_dists0_o = np.transpose(median_dists_o[l].reshape(ny, nx))
            median_dists0_o=np.flipud(median_dists0_o)
            write_matrix(median_dists0_o, 'lagr_data/median_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_dists0_o_all = np.transpose(median_dists_o_all[l].reshape(ny, nx))
            median_dists0_o_all=np.flipud(median_dists0_o_all)
            write_matrix(median_dists0_o_all, 'lagr_data/median_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_dists0 = np.transpose(sum_dists[l].reshape(ny, nx))
            sum_dists0=np.flipud(sum_dists0)
            write_matrix(sum_dists0, 'lagr_data/sum_dists_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_dists0_all = np.transpose(sum_dists_all[l].reshape(ny, nx))
            sum_dists0_all=np.flipud(sum_dists0_all)
            write_matrix(sum_dists0_all, 'lagr_data/sum_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_dists0_o = np.transpose(sum_dists_o[l].reshape(ny, nx))
            sum_dists0_o=np.flipud(sum_dists0_o)
            write_matrix(sum_dists0_o, 'lagr_data/sum_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            sum_dists0_o_all = np.transpose(sum_dists_o_all[l].reshape(ny, nx))
            sum_dists0_o_all=np.flipud(sum_dists0_o_all)
            write_matrix(sum_dists0_o, 'lagr_data/sum_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaT0 = np.transpose(sd_deltaT[l].reshape(ny, nx))
            sd_deltaT0=np.flipud(sd_deltaT0)
            write_matrix(sd_deltaT0, 'lagr_data/sd_deltaT_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            sd_deltaN0 = np.transpose(sd_deltaN[l].reshape(ny, nx))
            sd_deltaN0=np.flipud(sd_deltaN0)
            write_matrix(sd_deltaN0, 'lagr_data/sd_deltaN_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            sd_deltaL0 = np.transpose(sd_deltaL[l].reshape(ny, nx))
            sd_deltaL0=np.flipud(sd_deltaL0)
            write_matrix(sd_deltaL0, 'lagr_data/sd_deltaL_'+suff+'_'+months_names[l]+'.txt', ' ')
            
            sd_deltaT0_opt = np.transpose(sd_deltaT_opt[l].reshape(ny, nx))
            sd_deltaT0_opt=np.flipud(sd_deltaT0_opt)
            write_matrix(sd_deltaT0_opt, 'lagr_data/sd_deltaT_opt'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaN0_opt = np.transpose(sd_deltaN_opt[l].reshape(ny, nx))
            sd_deltaN0_opt=np.flipud(sd_deltaN0_opt)
            write_matrix(sd_deltaN0_opt, 'lagr_data/sd_deltaN_opt_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaT0_all = np.transpose(sd_deltaT_all[l].reshape(ny, nx))
            sd_deltaT0_all=np.flipud(sd_deltaT0_all)
            write_matrix(sd_deltaT0_all, 'lagr_data/sd_deltaT_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaN0_all = np.transpose(sd_deltaN_all[l].reshape(ny, nx))
            sd_deltaN0_all=np.flipud(sd_deltaN0_all)
            write_matrix(sd_deltaN0_all, 'lagr_data/sd_deltaN_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaL0_all = np.transpose(sd_deltaL_all[l].reshape(ny, nx))
            sd_deltaL0_all=np.flipud(sd_deltaL0_all)
            write_matrix(sd_deltaL0_all, 'lagr_data/sd_deltaL_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaT0_opt_all = np.transpose(sd_deltaT_opt_all[l].reshape(ny, nx))
            sd_deltaT0_opt_all=np.flipud(sd_deltaT0_opt_all)
            write_matrix(sd_deltaT0_opt_all, 'lagr_data/sd_deltaT_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_deltaN0_opt_all = np.transpose(sd_deltaN_opt_all[l].reshape(ny, nx))
            sd_deltaN0_opt_all=np.flipud(sd_deltaN0_opt_all)
            write_matrix(sd_deltaN0_opt_all, 'lagr_data/sd_deltaN_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_divs0 = np.transpose(sd_divs[l].reshape(ny, nx))
            sd_divs0=np.flipud(sd_divs0)
            write_matrix(sd_divs0, 'lagr_data/sd_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            sd_divs0_all = np.transpose(sd_divs_all[l].reshape(ny, nx))
            sd_divs0_all=np.flipud(sd_divs0_all)
            write_matrix(sd_divs0_all, 'lagr_data/sd_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_divs0_o = np.transpose(sd_divs_o[l].reshape(ny, nx))
            sd_divs0_o=np.flipud(sd_divs0_o)
            write_matrix(sd_divs0_o, 'lagr_data/sd_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_divs0_o_all = np.transpose(sd_divs_o_all[l].reshape(ny, nx))
            sd_divs0_o_all=np.flipud(sd_divs0_o_all)
            write_matrix(sd_divs0_o, 'lagr_data/sd_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_dists0 = np.transpose(sd_dists[l].reshape(ny, nx))
            sd_dists0=np.flipud(sd_dists0)
            write_matrix(sd_dists0, 'lagr_data/sd_dists_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            sd_dists0_all = np.transpose(sd_dists_all[l].reshape(ny, nx))
            sd_dists0_all=np.flipud(sd_dists0_all)
            write_matrix(sd_dists0_all, 'lagr_data/sd_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_dists0_o = np.transpose(sd_dists_o[l].reshape(ny, nx))
            sd_dists0_o=np.flipud(sd_dists0_o)
            write_matrix(sd_dists0_o, 'lagr_data/sd_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')

            sd_dists0_o_all = np.transpose(sd_dists_o_all[l].reshape(ny, nx))
            sd_dists0_o_all=np.flipud(sd_dists0_o_all)
            write_matrix(sd_dists0_o_all, 'lagr_data/sd_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            
            n_parts0 = np.transpose(n_parts[l].reshape(ny, nx))
            n_parts0=np.flipud(n_parts0)
            write_matrix(n_parts0, 'lagr_data/n_parts_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            n_deaths0_euler = np.transpose(n_deaths_euler[l].reshape(ny, nx))
            n_deaths0_euler=np.flipud(n_deaths0_euler)
            write_matrix(n_deaths0_euler, 'lagr_data/n_deaths_euler_'+suff+'_'+months_names[l]+'.txt', ' ')
            
            delta_deaths0 = np.transpose(delta_deaths[l].reshape(ny, nx))
            delta_deaths0 = np.flipud(delta_deaths0)
            write_matrix(delta_deaths0, 'lagr_data/delta_deaths_'+suff+'_'+months_names[l]+'.txt', ' ')
        
            delta_deaths0_perc = np.transpose(delta_deaths_perc[l].reshape(ny, nx))
            delta_deaths0_perc=np.flipud(delta_deaths0_perc)
            write_matrix(delta_deaths0_perc, 'lagr_data/delta_deaths_perc_'+suff+'_'+months_names[l]+'.txt', ' ')

            n_parts0_all = np.transpose(n_parts[l].reshape(ny, nx))
            n_parts0_all=np.flipud(n_parts0_all)
            write_matrix(n_parts0_all, 'lagr_data/n_parts_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            #n_deaths0_euler_all = np.transpose(n_deaths_euler_all[l].reshape(ny, nx))
            #n_deaths0_euler_all=np.flipud(n_deaths0_euler_all)
            #write_matrix(n_deaths0_euler_all, 'lagr_data/n_deaths_euler_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            delta_deaths0_all = np.transpose(delta_deaths_all[l].reshape(ny, nx))
            delta_deaths0_all = np.flipud(delta_deaths0_all)
            write_matrix(delta_deaths0_all, 'lagr_data/delta_deaths_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            delta_deaths0_perc_all = np.transpose(delta_deaths_perc_all[l].reshape(ny, nx))
            delta_deaths0_perc_all=np.flipud(delta_deaths0_perc_all)
            write_matrix(delta_deaths0_perc_all, 'lagr_data/delta_deaths_perc_all_'+suff+'_'+months_names[l]+'.txt', ' ')
        else:
            median_deltaT0=load_matrix('lagr_data/median_deltaT_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaN0=load_matrix('lagr_data/median_deltaN_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaL0=load_matrix('lagr_data/median_deltaL_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaT0_opt=load_matrix('lagr_data/median_deltaT_opt_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaN0_opt=load_matrix('lagr_data/median_deltaN_opt_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaT0_all=load_matrix('lagr_data/median_deltaT_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaN0_all=load_matrix('lagr_data/median_deltaN_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaL0_all=load_matrix('lagr_data/median_deltaL_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaT0_opt_all=load_matrix('lagr_data/median_deltaT_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_deltaN0_opt_all=load_matrix('lagr_data/median_deltaN_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_divs0=load_matrix('lagr_data/median_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_divs0_all=load_matrix('lagr_data/median_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_divs0_o=load_matrix('lagr_data/median_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_divs0_o_all=load_matrix('lagr_data/median_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_divs0=load_matrix('lagr_data/sum_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_divs0_all=load_matrix('lagr_data/sum_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_divs0_o=load_matrix('lagr_data/sum_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_divs0_o_all=load_matrix('lagr_data/sum_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_dists0=load_matrix('lagr_data/median_dists_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_dists0_all=load_matrix('lagr_data/median_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_dists0_o=load_matrix('lagr_data/median_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            median_dists0_o_all=load_matrix('lagr_data/median_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_dists0=load_matrix('lagr_data/sum_dists_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_dists0_all=load_matrix('lagr_data/sum_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_dists0_o=load_matrix('lagr_data/sum_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            sum_dists0_o_all=load_matrix('lagr_data/sum_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaT0=load_matrix('lagr_data/sd_deltaT_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaN0=load_matrix('lagr_data/sd_deltaN_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaL0=load_matrix('lagr_data/sd_deltaL_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaT0_opt=load_matrix('lagr_data/sd_deltaT_opt_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaN0_opt=load_matrix('lagr_data/sd_deltaN_opt_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaT0_all=load_matrix('lagr_data/sd_deltaT_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaN0_all=load_matrix('lagr_data/sd_deltaN_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaL0_all=load_matrix('lagr_data/sd_deltaL_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaT0_opt_all=load_matrix('lagr_data/sd_deltaT_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_deltaN0_opt_all=load_matrix('lagr_data/sd_deltaN_opt_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_divs0=load_matrix('lagr_data/sd_divs_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_divs0_all=load_matrix('lagr_data/sd_divs_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_divs0_o=load_matrix('lagr_data/sd_divs_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_divs0_o_all=load_matrix('lagr_data/sd_divs_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_dists0=load_matrix('lagr_data/sd_dists_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_dists0_all=load_matrix('lagr_data/sd_dists_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_dists0_o=load_matrix('lagr_data/sd_dists_o_'+suff+'_'+months_names[l]+'.txt', ' ')
            sd_dists0_o_all=load_matrix('lagr_data/sd_dists_o_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            n_parts0=load_matrix('lagr_data/n_parts_'+suff+'_'+months_names[l]+'.txt', ' ')
            n_deaths0_euler=load_matrix('lagr_data/n_deaths_euler_'+suff+'_'+months_names[l]+'.txt', ' ')
            delta_deaths0=load_matrix('lagr_data/delta_deaths_'+suff+'_'+months_names[l]+'.txt', ' ')
            delta_deaths0_perc=load_matrix('lagr_data/delta_deaths_perc_'+suff+'_'+months_names[l]+'.txt', ' ')
            n_parts0_all=load_matrix('lagr_data/n_parts_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            delta_deaths0_all=load_matrix('lagr_data/delta_deaths_all_'+suff+'_'+months_names[l]+'.txt', ' ')
            delta_deaths0_perc_all=load_matrix('lagr_data/delta_deaths_perc_all_'+suff+'_'+months_names[l]+'.txt', ' ')

            median_deltaT0=np.array(median_deltaT0)
            median_deltaN0=np.array(median_deltaN0)
            median_deltaL0=np.array(median_deltaL0)
            median_deltaT0_opt=np.array(median_deltaT0_opt)
            median_deltaN0_opt=np.array(median_deltaN0_opt)
            median_deltaT0_all=np.array(median_deltaT0_all)
            median_deltaN0_all=np.array(median_deltaN0_all)
            median_deltaL0_all=np.array(median_deltaL0_all)
            median_deltaT0_opt_all=np.array(median_deltaT0_opt_all)
            median_deltaN0_opt_all=np.array(median_deltaN0_opt_all)
            median_divs0=np.array(median_divs0)
            median_divs0_all=np.array(median_divs0_all)
            median_divs0_o=np.array(median_divs0_o)
            median_divs0_o_all=np.array(median_divs0_o_all)
            sum_divs0=np.array(sum_divs0)
            sum_divs0_all=np.array(sum_divs0_all)
            sum_divs0_o=np.array(sum_divs0_o)
            sum_divs0_o_all=np.array(sum_divs0_o_all)
            median_dists0=np.array(median_dists0)
            median_dists0_all=np.array(median_dists0_all)
            median_dists0_o=np.array(median_dists0_o)
            median_dists0_o_all=np.array(median_dists0_o_all)
            sum_dists0=np.array(sum_dists0)
            sum_dists0_all=np.array(sum_dists0_all)
            sum_dists0_o=np.array(sum_dists0_o)
            sum_dists0_o_all=np.array(sum_dists0_o_all)
            sd_deltaT0=np.array(sd_deltaT0)
            sd_deltaN0=np.array(sd_deltaN0)
            sd_deltaL0=np.array(sd_deltaL0)
            sd_deltaT0_opt=np.array(sd_deltaT0_opt)
            sd_deltaN0_opt=np.array(sd_deltaN0_opt)
            sd_deltaT0_all=np.array(sd_deltaT0_all)
            sd_deltaN0_all=np.array(sd_deltaN0_all)
            sd_deltaL0_all=np.array(sd_deltaL0_all)
            sd_deltaT0_opt_all=np.array(sd_deltaT0_opt_all)
            sd_deltaN0_opt_all=np.array(sd_deltaN0_opt_all)
            sd_divs0=np.array(sd_divs0)
            sd_divs0_all=np.array(sd_divs0_all)
            sd_divs0_o=np.array(sd_divs0_o)
            sd_divs0_o_all=np.array(sd_divs0_o_all)
            sd_dists0=np.array(sd_dists0)
            sd_dists0_all=np.array(sd_dists0_all)
            sd_dists0_o=np.array(sd_dists0_o)
            sd_dists0_o_all=np.array(sd_dists0_o_all)
            n_parts0=np.array(n_parts0)
            n_deaths0_euler=np.array(n_deaths0_euler)
            delta_deaths0=np.array(delta_deaths0)
            delta_deaths0_perc=np.array(delta_deaths0_perc)
            n_parts0_all=np.array(n_parts0_all)
            delta_deaths0_all=np.array(delta_deaths0_all)
            delta_deaths0_perc_all=np.array(delta_deaths0_perc_all)



        #X = np.arange(125 * 145).reshape(125, 145).T

  #with PdfPages("lagrangian_variability_"+suff+".pdf") as pdf:

        absmx=np.nanpercentile(abs(median_deltaT0), 99)#max([abs(np.nanmin(median_deltaT0)), abs(np.nanmax(median_deltaT0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaT0, "RdBu_r", r'$\Delta T$ (°C) '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaT0, 99)
        fg=make_figure(sd_deltaT0, "magma", r'sd $\Delta T$ (°C) '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaT0_opt), 99)#max([abs(np.nanmin(median_deltaT0)), abs(np.nanmax(median_deltaT0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaT0_opt, "RdBu_r", r'$\Delta T$ (°C) opt '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaT0_opt, 99)
        fg=make_figure(sd_deltaT0_opt, "magma", r'sd $\Delta T$ (°C) opt '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)
        
        absmx=np.nanpercentile(abs(median_deltaT0_all), 99)#max([abs(np.nanmin(median_deltaT0)), abs(np.nanmax(median_deltaT0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaT0_all, "RdBu_r", r'$\Delta T$ (°C) all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaT0_all, 99)
        fg=make_figure(sd_deltaT0_all, "magma", r'sd $\Delta T$ (°C) all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaT0_opt_all), 99)#max([abs(np.nanmin(median_deltaT0)), abs(np.nanmax(median_deltaT0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaT0_opt_all, "RdBu_r", r'$\Delta T$ (°C) opt all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaT0_opt_all, 99)
        fg=make_figure(sd_deltaT0_opt_all, "magma", r'sd $\Delta T$ (°C) opt all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)


        absmx=np.nanpercentile(abs(median_deltaN0), 99)#max([abs(np.nanmin(median_deltaN0)), abs(np.nanmax(median_deltaN0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaN0, "BrBG_r", r'$\Delta N$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaN0, 99)
        fg=make_figure(sd_deltaN0, "magma", r'sd $\Delta N$ (°C) '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaN0_opt), 99)#max([abs(np.nanmin(median_deltaN0)), abs(np.nanmax(median_deltaN0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaN0_opt, "BrBG_r", r'$\Delta N$ opt '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaN0_opt, 99)
        fg=make_figure(sd_deltaN0, "magma", r'sd $\Delta N$ opt '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaN0_all), 99)#max([abs(np.nanmin(median_deltaN0)), abs(np.nanmax(median_deltaN0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaN0_all, "BrBG_r", r'$\Delta N$ all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaN0_all, 99)
        fg=make_figure(sd_deltaN0_all, "magma", r'sd $\Delta N$ all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaN0_opt_all), 99)#max([abs(np.nanmin(median_deltaN0)), abs(np.nanmax(median_deltaN0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaN0_opt_all, "BrBG_r", r'$\Delta N$ opt all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaN0_opt_all, 99)
        fg=make_figure(sd_deltaN0_opt_all, "magma", r'sd $\Delta N$ opt all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaL0), 99)#max([abs(np.nanmin(median_deltaL0)), abs(np.nanmax(median_deltaL0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaL0, "PuOr_r", r'$\Delta L$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaL0, 99)
        fg=make_figure(sd_deltaL0, "magma", r'sd $\Delta L$ (°C) '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(median_deltaL0_all), 99)#max([abs(np.nanmin(median_deltaL0)), abs(np.nanmax(median_deltaL0))])
        mi=-absmx
        mx=absmx
        fg=make_figure(median_deltaL0_all, "PuOr_r", r'$\Delta L all$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_deltaL0_all, 99)
        fg=make_figure(sd_deltaL0_all, "magma", r'sd $\Delta L all$ (°C) '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)


        mi=0
        mx=np.nanpercentile(median_divs0, 99)
        fg=make_figure(median_divs0, "viridis", 'N divisions '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_divs0, 99)
        fg=make_figure(sum_divs0, "cividis", 'N divisions tot '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_divs0, 99)
        fg=make_figure(sd_divs0, "magma", r'sd divisions '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_divs0_all, 99)
        fg=make_figure(median_divs0_all, "viridis", 'N divisions all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_divs0_all, 99)
        fg=make_figure(sum_divs0_all, "cividis", 'N divisions tot all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_divs0_all, 99)
        fg=make_figure(sd_divs0_all, "magma", r'sd divisions all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_divs0_o, 99)
        fg=make_figure(median_divs0_o, "viridis", 'N divisions ori '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_divs0_o, 99)
        fg=make_figure(sum_divs0_o, "cividis", 'N divisions ori tot '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)


        mi=0
        mx=np.nanpercentile(sd_divs0_o, 99)
        fg=make_figure(sd_divs0_o, "magma", r'sd divisions ori '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_divs0_o_all, 99)
        fg=make_figure(median_divs0_o, "viridis", 'N divisions ori all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_divs0_o_all, 99)
        fg=make_figure(sum_divs0_o_all, "cividis", 'N divisions ori tot all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)


        mi=0
        mx=np.nanpercentile(sd_divs0_o_all, 99)
        fg=make_figure(sd_divs0_o_all, "magma", r'sd divisions ori all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)
    
        mi=0
        mx=np.nanpercentile(median_dists0, 99)
        print('mxdist'+str(l))
        print(mx)
        fg=make_figure(median_dists0, "inferno", 'Lagr distance '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_dists0, 99)
        print('mxdist sum'+str(l))
        print(mx)
        fg=make_figure(sum_dists0, "summer", 'Lagr distance tot'+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_dists0, 99)
        fg=make_figure(sd_dists0, "magma", r'sd Lagr distance '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_dists0_all, 99)
        print('mxdist'+str(l))
        print(mx)
        fg=make_figure(median_dists0_all, "inferno", 'Lagr distance all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_dists0_all, 99)
        print('mxdist sum'+str(l))
        print(mx)
        fg=make_figure(sum_dists0_all, "summer", 'Lagr distance tot all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_dists0_all, 99)
        fg=make_figure(sd_dists0_all, "magma", r'sd Lagr distance all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_dists0_o, 99)
        print('mxdist o '+str(l))
        print(mx)
        fg=make_figure(median_dists0_o, "inferno", 'Lagr distance ori '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_dists0_o, 99)
        print('mxdist o sum'+str(l))
        print(mx)
        fg=make_figure(sum_dists0_o, "summer", 'Lagr distance tot ori '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_dists0_o, 99)
        fg=make_figure(sd_dists0_o, "magma", r'sd Lagr distance ori '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(median_dists0_o_all, 99)
        print('mxdist o '+str(l))
        print(mx)
        fg=make_figure(median_dists0_o_all, "inferno", 'Lagr distance ori all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sum_dists0_o_all, 99)
        print('mxdist o sum'+str(l))
        print(mx)
        fg=make_figure(sum_dists0_o_all, "summer", 'Lagr distance tot ori all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(sd_dists0_o_all, 99)
        fg=make_figure(sd_dists0_o_all, "magma", r'sd Lagr distance ori all'+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(n_parts0, 99)
        fg=make_figure(n_parts0, "plasma", 'N particules '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(n_parts0_all, 99)
        fg=make_figure(n_parts0_all, "plasma", 'N particules deaths all '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        mi=0
        mx=np.nanpercentile(n_deaths0_euler, 99)
        fg=make_figure(n_deaths0_euler, "plasma", 'N deaths euler '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)


        absmx=np.nanpercentile(abs(delta_deaths0), 99)
        mi=-absmx
        mx=absmx
        fg=make_figure(delta_deaths0, "coolwarm", r'$\Delta deaths$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(delta_deaths0_all), 99)
        mi=-absmx
        mx=absmx
        fg=make_figure(delta_deaths0_all, "coolwarm", r'$\Delta deaths all$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(delta_deaths0_perc), 99)
        mi=-absmx
        mx=absmx
        fg=make_figure(delta_deaths0_perc, "coolwarm", r'$\Delta \% deaths$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)

        absmx=np.nanpercentile(abs(delta_deaths0_perc_all), 99)
        mi=-absmx
        mx=absmx
        fg=make_figure(delta_deaths0_perc_all, "coolwarm", r'$\Delta \% deaths all$ '+months_names[l], mi, mx)
        pdf.savefig(fg)
        plt.close(fg)



    #X = X.astype(float)
    #X[X > 10] = np.nan
    #fg=make_figure(X, "viridis", 'Ke', 0, 10)
    #pdf.savefig(fg)
    #plt.close(fg)
      if compute=='1':
        write_vector(np.array(days_surv), 'lagr_data/days_surv_'+suff+'.txt', ' ')
      else:
        days_surv=load_matrix('lagr_data/days_surv_'+suff+'.txt', ' ')
        days_surv = np.array(days_surv).flatten()
      fig, ax = plt.subplots(figsize=(7, 5))
      ax.hist(days_surv,bins=25,edgecolor='black',linewidth=0.5, color='black')
      ax.set_xlabel('Survival duration (days)')
      ax.set_ylabel('Number of particles')
      ax.set_title('Particle survival duration')
      ax.grid(axis='y', alpha=0.2)
      fig.tight_layout()
      pdf.savefig(fig)
      plt.close(fig)

      if compute=='1':
        write_vector(np.array(dists), 'lagr_data/dists_90_'+suff+'.txt', ' ')
      else:
        dists=load_matrix('lagr_data/dists_90_'+suff+'.txt', ' ')
        dists = np.array(dists).flatten()
      fig, ax = plt.subplots(figsize=(7, 5))
      #ax.hist(dists,bins=np.arange(0, max(dists) + 2) - 0.5,edgecolor='black',linewidth=0.5)
      ax.hist(dists,bins=25,edgecolor='black',linewidth=0.5, color='black')
      ax.set_xlabel('90 days lagrangian distance (km)')
      ax.set_ylabel('Number of particles')
      ax.set_title('Particle distance')
      ax.grid(axis='y', alpha=0.2)
      fig.tight_layout()
      pdf.savefig(fig)
      plt.close(fig)

      if compute=='1':
        write_vector(np.array(dists0), 'lagr_data/dists_'+suff+'.txt', ' ')
      else:
        dists0=load_matrix('lagr_data/dists_'+suff+'.txt', ' ')
        dists0 = np.array(dists0).flatten()
      fig, ax = plt.subplots(figsize=(7, 5))
      #ax.hist(dists0,bins=np.arange(0, max(dists0) + 2) - 0.5,edgecolor='black',linewidth=0.5)
      ax.hist(dists0,bins=25,edgecolor='black',linewidth=0.5, color='black')
      ax.set_xlabel('Total lagrangian distance  (km)')
      ax.set_ylabel('Number of particles')
      ax.set_title('Particle distance')
      ax.grid(axis='y', alpha=0.2)
      fig.tight_layout()
      pdf.savefig(fig)
      plt.close(fig)

      if compute=='1':
        write_vector(np.array(divs), 'lagr_data/divs_90_'+suff+'.txt', ' ')
      else:
        divs=load_matrix('lagr_data/divs_90_'+suff+'.txt', ' ')
        divs = np.array(divs).flatten()
      fig, ax = plt.subplots(figsize=(7, 5))
      #ax.hist(dists,bins=np.arange(0, max(dists) + 2) - 0.5,edgecolor='black',linewidth=0.5)
      ax.hist(divs,bins=20,edgecolor='black',linewidth=0.5, color='black')
      ax.set_xlabel('N divisions 90 days')
      ax.set_ylabel('Number of particles')
      ax.set_title('Particle divisions')
      ax.grid(axis='y', alpha=0.2)
      fig.tight_layout()
      pdf.savefig(fig)
      plt.close(fig)

      if compute=='1':
        write_vector(np.array(divs0), 'lagr_data/divs_'+suff+'.txt', ' ')
      else:
        divs0=load_matrix('lagr_data/divs_'+suff+'.txt', ' ')
        divs0 = np.array(divs0).flatten()
      fig, ax = plt.subplots(figsize=(7, 5))
      #ax.hist(dists0,bins=np.arange(0, max(dists0) + 2) - 0.5,edgecolor='black',linewidth=0.5)
      ax.hist(divs0,bins=20,edgecolor='black',linewidth=0.5, color='black')
      ax.set_xlabel('N divisions')
      ax.set_ylabel('Number of particles')
      ax.set_title('Particle divisions')
      ax.grid(axis='y', alpha=0.2)
      fig.tight_layout()
      pdf.savefig(fig)
      plt.close(fig)


  











