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
from scipy.stats import pearsonr
from sklearn.metrics import adjusted_rand_score
from scipy.spatial.distance import braycurtis

def to_float_or_nan(x):
    return np.nan if x in ("NA", "NaN", "nan", "") else np.float64(x)

def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
def load_matrix(name, sep):
    with open(name, 'r') as f:
        l = [[to_float_or_nan(num) for num in line.rstrip().split(sep)] for line in f]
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


def ccc(x, y):
    x = np.asarray(x)
    y = np.asarray(y)

    mask = np.isfinite(x) & np.isfinite(y)
    x = x[mask]
    y = y[mask]

    mean_x = np.mean(x)
    mean_y = np.mean(y)

    var_x = np.var(x, ddof=1)
    var_y = np.var(y, ddof=1)
    cov_xy = np.cov(x, y, ddof=1)[0, 1]

    return 2 * cov_xy / (
        var_x + var_y + (mean_x - mean_y)**2
    )
def correlogram(corr):
    # ---- Plot ----
    fig, ax = plt.subplots(figsize=(6.5, 5.5))

    # Focus the colormap on the observed high-positive range
    vmin = 0.5#np.nanmin(corr)
    vmax = 1

    # Remove upper triangle
    for j in range(n):
        for k in range(j):
            r = corr[j, k]

            if np.isfinite(r):
                ax.scatter(k, j,s=2300,c=[r],cmap='RdYlBu_r',vmin=vmin,vmax=1.0,marker='o',edgecolors='none')

                ax.text(k, j,f'{r:.2f}',ha='center',va='center',fontsize=13)

    # Remove frame
    for spine in ax.spines.values():
        spine.set_visible(False)
    labels = ['1', '10', '100', '1', '10', '100']

    ax.set_xlim(-0.5, n - 0.5)
    ax.set_ylim(n - 0.5, -0.5)

    ax.tick_params(axis='both',labelsize=15,length=0)
    ax.set_xticks(np.arange(n))
    ax.set_yticks(np.arange(n))
    ax.set_xticklabels(labels)
    ax.set_yticklabels(labels)

    ax.set_xlabel('')
    ax.set_ylabel('')
    sm = plt.cm.ScalarMappable(cmap='RdYlBu_r',norm=plt.Normalize(vmin=vmin, vmax=1.0))
    sm.set_array([])

    cbar = fig.colorbar(sm, ax=ax, fraction=0.046, pad=0.04)
    cbar.set_label('Pearson correlation')

    ax.set_title(pref)
    ax.set_aspect('equal')

    plt.tight_layout()
    return fig

if __name__ == '__main__':
    suffixes_ibm=['5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_2500000_10_1_5_1.0_dz2-0.45_vref1_1.0.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_2750000_10_1_5_1.0_dz2-0.45_vref10_1.0.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_3000000_10_1_5_1.0_dz2-0.45_vref100_1.0.txt']
    suffixes_euler=['5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref1_0_euler.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref10_0_euler.txt', '5__woa18__na_eddies_K1000__log_phi_na2_eddies_max2_min-005__na2_woa18_1_1_1_100_0_10_1_5_1.0_dz2-0.45_vref100_0_euler.txt']

    prefixes_ibm=['mean_Biomass_', 'mean_Richness_', 'mean_Shannon_', 'mean_sigma_','mean_dom_' ,'mean_biogeography_','time_series_all_','time_series_north_','time_series_south_','mean_CHL_']
    prefixes_euler=['../simulations_euler_3/mean_Biomass_', '../simulations_euler_3/mean_Richness_', '../simulations_euler_3/mean_Shannon_', '../simulations_euler_3/mean_sigma_', '../simulations_euler_3/mean_dom_',  '../simulations_euler_3/mean_biogeography_','../simulations_euler_3/time_series_all_','../simulations_euler_3/time_series_north_', '../simulations_euler_3/time_series_south_', '../simulations_euler_3/mean_CHL_']

    names=['Biomass', 'Richness', 'Shannon', 'sigma' ,'dom','biog','time-series_all','time-series_north','time-series_south','CHL']
    col_maps=[plt.get_cmap('viridis'), plt.get_cmap('magma'), plt.get_cmap('winter'),plt.get_cmap('cool'),'','','','','',plt.get_cmap('YlGn')] 

    to_plot_list=[[] for i in range(10)]

    
    for i in range(10):
        pibm=prefixes_ibm[i]
        peuler=prefixes_euler[i]
        for j in range(3):
            
            sibm=suffixes_ibm[j]
            m_ibm=load_matrix(pibm+sibm, sep=' ')
            to_plot_list[i].append(np.array(m_ibm))

            seuler=suffixes_euler[j]
            m_euler=load_matrix(peuler+seuler, sep=' ')
            to_plot_list[i].append(np.array(m_euler))

    chl_cop=load_matrix('mean_CHL_copernicus.txt', sep=' ')
    to_plot_list[9].append(chl_cop)
    
    titles=['IBM Vref 1', 'EULER Vref 1', 'IBM Vref 10', 'EULER Vref 10', 'IBM Vref 100', 'EULER Vref 100']
    titles_bis=['IBM Vref 1', 'EULER Vref 1', 'IBM Vref 10', 'EULER Vref 10', 'IBM Vref 100', 'EULER Vref 100', 'Copernicus']

    seq_lat=[2*(6+i)*73/54 for i in np.linspace(0, 40, 5)]
    seq_lon=[2*(2+i)*63/(62-10) for i in np.linspace(0, 40, 5)]
    x_label_list = ['60°W', '50°W' ,'40°W', '30°W', '20°W']
    y_label_list = ['60°N', '50°N' ,'40°N', '30°N', '20°N']
    
    inds_to_plot=[0,1,2,3,9]
    for i in inds_to_plot:
        map_list=to_plot_list[i]
        pref=names[i]
        col_map=col_maps[i]
        mi=0
        mxs=[]
        for j in range(len(map_list)):
            mx=np.nanmax(map_list[j])
            mxs.append(mx)
        mx=max(mxs)
        pp = PdfPages(pref+'_comparisons.pdf')
        for j in range(len(map_list)):
            fig,ax=plt.subplots(figsize=(9,10))
            ax.imshow(to_plot_list[i][j], vmin=0, vmax=mx, cmap=col_map)
            if i<4:
                plt.title(titles[j])
            else:
                plt.title(titles_bis[j])
            ax.set_xticks(seq_lon)
            ax.set_yticks(seq_lat)
            ax.set_xticklabels(x_label_list, fontsize=30, rotation='vertical')
            ax.set_yticklabels(y_label_list, fontsize=30)
            cbar=fig.colorbar(cm.ScalarMappable(norm=matplotlib.colors.Normalize(vmin=0, vmax=mx), cmap=col_map), ax=ax)
            cbar.ax.tick_params(labelsize=30)
            plt.tight_layout(rect=[0,0.03,1,0.95])
            pp.savefig()


        pp.close()
    
    order = [0, 2, 4, 1, 3, 5]
    for i in range(9):
        map_list=to_plot_list[i]
        pref=names[i]
            # Reorder maps
        maps = [np.asarray(map_list[j]).ravel() for j in order]

        n = len(maps)
        corr = np.full((n, n), np.nan)
        cccs= np.full((n, n), np.nan)
        # Pairwise correlations, ignoring NaNs
        for j in range(n):
            for k in range(n):
                if j>k:
                    valid = np.isfinite(maps[j]) & np.isfinite(maps[k])

                    if valid.sum() > 1:
                        if i<4:
                            corr[j, k] = np.corrcoef(maps[j][valid],maps[k][valid])[0, 1]
                            cccs[j, k] = ccc(maps[j][valid],maps[k][valid])
                        elif i==4:
                            # Adjusted Rand Index between partitions
                            valid = np.isfinite(maps[j]) & np.isfinite(maps[k])

                            if valid.sum() > 1:
                                corr[j, k] = adjusted_rand_score(maps[j][valid].astype(int),maps[k][valid].astype(int)) 
                               
                        elif i>=5:
                            a = np.asarray(maps[j]).ravel()
                            b = np.asarray(maps[k]).ravel()

                            valid = np.isfinite(a) & np.isfinite(b)

                            if valid.sum() > 1:
                                corr[j, k] = 1 - braycurtis(a[valid], b[valid])

        fig=correlogram(corr)
        with PdfPages(pref + '_correlogram.pdf') as pp:
            pp.savefig(fig, bbox_inches='tight')

        plt.close(fig)
        if i<4:
            fig0 = correlogram(cccs)
            with PdfPages(pref + '_correlogram_ccc.pdf') as pp:
                pp.savefig(fig0, bbox_inches='tight')

            plt.close(fig0)

    vecs=to_plot_list[9]
    v3 = vecs[6]
    v3 = np.ravel(v3)
    pp = PdfPages('CHL_correlations.pdf')

    for i in range(6):
        fig, ax = plt.subplots(figsize=(8, 8))
        x = vecs[i]
        x = np.ravel(x)
        print(x.dtype, v3.dtype)

        mask = (~np.isnan(x)) & (~np.isnan(v3)) & (x > 0)

        x_clean = x[mask]
        v3_clean = v3[mask]
        
        # Compute Pearson r and p
        r, p = pearsonr(x_clean, v3_clean)
        cc=ccc(x_clean, v3_clean)
        rmse = np.sqrt(np.mean((x_clean - v3_clean)**2))

        ax.scatter(v3_clean, x_clean, color='grey')
        ax.set_ylabel('Model CHL', fontsize=18)
        ax.set_xlabel("Copernicus CHL", fontsize=18)

        ax.set_title(f"r = {r:.3f}, p = {p:.3g}, cc={cc:.3g}, rmse={rmse:.3g}", fontsize=20)

        # y = x line
        mn = min(x_clean.min(), v3_clean.min())
        mx = max(x_clean.max(), v3_clean.max())
        ax.plot([mn, mx], [mn, mx], linestyle='-', color='black', linewidth=2)
        plt.tick_params(axis='both', labelsize=18)

        plt.tight_layout()
        pp.savefig()
    pp.close()


    vecs=to_plot_list[0]
    pp = PdfPages('Biomass_correlations.pdf')
    for i in range(3):
        fig, ax = plt.subplots(figsize=(8, 8))
        x = vecs[2*(i+1)-2]
        x = np.ravel(x)
        y= vecs[2*(i+1)-1]
        y= np.ravel(y)
        mask = ~np.isnan(x) & ~np.isnan(y)

        x_clean = x[mask]
        y_clean = y[mask]

        # Compute Pearson r and p
        r, p = pearsonr(x_clean, y_clean)

        ax.scatter(x_clean, y_clean, color='grey')
        ax.set_ylabel('Euler N', fontsize=18)
        ax.set_xlabel("IBM N", fontsize=18)

        ax.set_title(f"r = {r:.3f}, p = {p:.3g}", fontsize=20)

        # y = x line
        mn = min(x_clean.min(), y_clean.min())
        mx = max(x_clean.max(), y_clean.max())
        ax.plot([mn, mx], [mn, mx], linestyle='-', color='black', linewidth=2)
        plt.tick_params(axis='both', labelsize=18)

        plt.tight_layout()
        pp.savefig()
    pp.close()






