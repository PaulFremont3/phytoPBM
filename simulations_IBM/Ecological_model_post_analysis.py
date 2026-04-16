#!/bin/env/usr/env python
import numpy as np
import matplotlib
matplotlib.use('pdf')
import matplotlib.pyplot as plt
import matplotlib.cm as cm
import seaborn as sns
import random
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
from matplotlib import cm
n_colors = 10
colours = cm.rainbow(np.linspace(0, 1, n_colors))

def save_obj(obj, name ):
    with open( name + '.pkl', 'wb') as f:
        pickle.dump(obj, f, pickle.HIGHEST_PROTOCOL)

def load_obj(name ):
    with open( name + '.pkl', 'rb') as f:
        return pickle.load(f)
def load_matrix(name, sep):
    with open(name, 'r') as f:
        l = [[float(num) for num in line.rstrip().split(sep)] for line in f]
    f.close()
    return(l)
def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [float(num) for num in line.split(sep)]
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
def distance_bc(h):
  du=map(lambda x:1 if sum(x)==0.0 and sum(h)==0.0 else sum(abs(x-h))/sum(abs(x+h)) , obs_mat)
  return list(du)

plt.rcParams.update({
    'xtick.major.width': 2,
    'ytick.major.width': 2,
    'xtick.minor.width': 2,
    'ytick.minor.width': 2,
    'axes.linewidth': 2,
    'xtick.major.size': 8,
    'ytick.major.size': 8,
    'xtick.minor.size': 5,
    'ytick.minor.size': 5,
    'lines.linewidth': 6
})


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
  gt=str(sys.argv[13])
  gr=str(sys.argv[14])
  vref=str(sys.argv[15])
  nyt=str(sys.argv[16])
  year=int(sys.argv[17])
  #thresh_death=1e-5
  st=24
  suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+gt+'_'+gr+'_vref'+vref+'_'+nyt+'.txt'
  suffix_pdf = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+gt+'_'+gr+'_vref'+vref+'_'+nyt+'.pdf'
  suffix_png= num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+gt+'_'+gr+'_vref'+vref+'_'+nyt+'.png'
  follow_B = load_vector('follow_B_'+suffix_txt, sep=' ')
  #print(follow_B)
  follow_B_species= load_matrix('follow_B/follow_B_species_'+suffix_txt, sep=' ')
  follow_B_species_n= load_matrix('follow_B/follow_B_species_n_'+suffix_txt, sep=' ')
  follow_B_species_s= load_matrix('follow_B/follow_B_species_s_'+suffix_txt, sep=' ')
  
  gt_list=['2', '3', '4', '5']
  if gt in gt_list:
    follow_Z=load_vector('follow_Z_'+suffix_txt, sep=' ')
    follow_Z_n=load_vector('follow_Z_n_'+suffix_txt, sep=' ')
    follow_Z_s=load_vector('follow_Z_s_'+suffix_txt, sep=' ')

  #print(follow_B_species)
  Nc = load_vector('Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Vs = load_vector('Vs_'+num_exp+'.txt', sep=' ')
  Qs= load_vector('Qps_'+num_exp+'.txt', sep=' ')
  mumax = load_vector('mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
  Topt = load_vector('Topts_'+num_exp+'.txt', sep=' ')
  #Topts_pos = list(np.linspace(1+273.15, 25+273.15, 10))
  #print(Topts_pos)
  Topts_pos = [271.15+4*i for i in range(10)]
  #Topts_pos = [round(To, 3) for To in Topts_pos]
  print(Topts_pos)
  markers = ['o', 's', '+', 'x', '*', 'D', 'd', 'H', 'p', 'v']
  n_colors = len(markers)
  #T_opt_colos = cm.rainbow(np.linspace(0, 1, n_colors))
  #T_opt_colos = rainbow(length(markers))
  T_opt_colos =["#FF0099", "#CC00FF", "#3300FF", "#0066FF", "#00FFFF" ,"#00FF66", "#33FF00", "#CCFF00" ,"#FF9900" ,"#FF0000"]
  Nc_ord=[]
  Vs_ord=[]
  mumax_ord=[]
  Topt_ord=[]
  Topt_col=[]
  Topts=[]
  ind_ord=[]
  n_sp=int(n_spe)
  for i in range(4):
    s=np.argsort(mumax[(i*n_sp):(i*n_sp+n_sp)])+i*n_sp
    print(s)
    mumax_ord = mumax_ord+[mumax[j] for j in s]
    Nc_ord = Nc_ord+[Nc[j] for j in s]
    Vs_ord = Vs_ord+[Vs[j] for j in s]
    Topt_ord = Topt_ord + [markers[Topts_pos.index(Topt[j])] for j in s]
    Topt_col= Topt_col + [T_opt_colos[Topts_pos.index(Topt[j])] for j in s]
    #print([T_opt_colos[Topts_pos.index(Topt[j])] for j in s])
    #print([Topt[j]-273.15 for j in s])
    Topts = Topts + [Topt[j]-273.15 for j in s]
    ind_ord=ind_ord+list(s) 

  plt.figure(figsize=(9,6), dpi=100)
  for mar in markers:
    plt.scatter(0,0, marker=mar, color='black')
  leg_vec0 = [str(t)+' °K' for t in Topts_pos]
  plt.legend(leg_vec0, ncol=2, fontsize=10,markerscale=0.5)  
  plt.savefig('legend_topts.pdf')
  plt.close()
  #current_palette = sns.color_palette('colorblind')
  #current_palette=sns.color_palette("husl", 8)
  #current_palette=current_palette+sns.color_palette("Paired")
  #darkblue=Color('darkblue')
      #colors=list(darkblue.range_to(Color('darkred'),100))
      #current_palette=[j.rgb for j in colors]
  greens=sns.color_palette("Greens", round(n_sp/(0.75)))
  blues=sns.color_palette("Blues", round(n_sp/(0.75)))
  reds=sns.color_palette("Reds", round(n_sp/(0.75)))
  purples=sns.color_palette("Purples", round(n_sp/(0.75)))
  random.seed(1)
  random.shuffle(greens)
  random.shuffle(blues)
  random.shuffle(reds)
  random.shuffle(purples)

  n_steps=len(follow_B_species[1])
  print(n_steps)
  n_years=round(n_steps/st/365, 0)
  n_species_tot=len(follow_B_species)

  #greens[len(greens)-1-idx]=(143/255, 188/255, 143/255)
  #with open("testo.txt", "w") as f:  
  #  f.write(str(len(greens)))
  #current_palette=sns.color_palette(
  #current_palette =sns.dark_palette("Greens", n_sp)+ sns.dark_palette("Blues", n_sp)+sns.dark_palette("Reds", n_sp)+ sns.dark_palette("Purples", n_sp)
  current_palette = greens[(len(greens)-1-n_sp):(len(greens)-1)] + blues[(len(greens)-1-n_sp):(len(greens)-1)] + reds[(len(greens)-1-n_sp):(len(greens)-1)] + purples[(len(greens)-1-n_sp):(len(greens)-1)]
  # change color of diatom 93
  diats=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))])]
  idx = diats.index('Diatoms 93')
  current_palette[idx]=(143/255, 188/255, 143/255)
  
  lenlo=125
  lenlt=145
  #lenlo1=63
  #lenlt1=73
  lonis = np.linspace(5.e6/lenlo/2, 5.e6-5.e6/lenlo/2,lenlo, dtype=np.float32)
  latis = np.linspace(5.e6/lenlo/2, 5.8*1.e6-5.e6/lenlo/2, lenlt, dtype=np.float32)

  for x, y, co, m in zip(Vs_ord, mumax_ord, current_palette, Topt_ord):
    plt.scatter(x, y, color=co, marker='o')
  plt.xlim([min(Vs), max(Vs)])
  plt.xscale('log')
  plt.xlabel('V', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.savefig('mumax_volume_trade_off_col_'+num_exp+'.pdf')
  plt.close()
  
  for x, y, co, m in zip(Nc_ord, mumax_ord, current_palette, Topt_ord):
                plt.scatter(x, y, color=co, marker=m)
  #plt.scatter(mumax_ord, Nc_ord,color=current_palette)
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  plt.savefig('mumax_Nc_trade_off_col_'+num_exp+'.pdf')
  plt.close()
  
  for x, y, co, m in zip(Nc_ord, mumax_ord, current_palette, Topt_ord):
    plt.scatter(x, y, color=co, marker="o")
  #plt.scatter(mumax_ord, Nc_ord,color=current_palette)
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  plt.savefig('mumax_Nc_trade_off_'+num_exp+'.pdf')
  plt.close()

  #Topts_bins = [round(tu, 3) for tu in  np.linspace(1, 25, 10)]
  #Topts_bins = Topts_bins + [25+2.667]
  Topts_bins = Topts_pos + [Topts_pos[len(Topts_pos)-1]+4] 
  Topts_bins = [Top - 273.15 for Top in Topts_bins]
  pp = PdfPages('mumax_Nc_trade_off_coltemp_'+num_exp+'.pdf')
  plt.figure(figsize=(9,6), dpi=100)
  for x, y, co, m, colo in zip(Nc_ord, mumax_ord, current_palette, Topt_ord, Topt_col):
    plt.scatter(x, y, color=colo, marker="o")
  #plt.scatter(mumax_ord, Nc_ord,color=current_palette)
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  #plt.savefig('mumax_Nc_trade_off_coltemp_'+num_exp+'.pdf')
  pp.savefig()
  plt.close()
  plt.hist(Topts, bins=Topts_bins)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.ylabel('Number of species', fontsize=35)
  plt.xlabel('Optimal growth temperature', fontsize=35)
  pp.savefig()
  pp.close()
  plt.close()    
  

  if gt in gt_list:
    follow_B_n=np.zeros(n_steps)
    follow_B_s=np.zeros(n_steps)
    for i in range(n_sp*4):
      follow_B_n=np.add(follow_B_n,  np.array(follow_B_species_n[i]))
      follow_B_s=np.add(follow_B_s,  np.array(follow_B_species_s[i]))
    Bn=np.array(follow_B_n)[0:n_steps]/(len(latis)*len(lonis)/2)
    Zn=np.array(follow_Z_n)[0:n_steps]/(len(latis)*len(lonis)/2)
    Bs=np.array(follow_B_s)[0:n_steps]/(len(latis)*len(lonis)/2)
    Zs=np.array(follow_Z_s)[0:n_steps]/(len(latis)*len(lonis)/2)
    Ba=np.array(follow_B)[0:n_steps]/(len(latis)*len(lonis))
    Za=np.array(follow_Z)[0:n_steps]/(len(latis)*len(lonis))
    dtB=list((Ba, Bn, Bs))
    dtZ=list((Za, Zn, Zs))
    pp = PdfPages('global_concentrations_PZ__'+suffix_pdf)
    for ji in range(3):
      y=dtB[ji]
      zo=dtZ[ji]
      plt.figure(figsize=(15,10), dpi=100)
      plt.plot(np.array(list(range(n_steps)))/st,y, color='black')
      plt.plot(np.array(list(range(n_steps)))/st,zo, color='gray')
      plt.xlabel('Time (days)', fontsize=35)
      if ji==0:
          plt.ylim((0,0.08))
      if ji==1:
          plt.ylim((0,0.10))
      if ji==2:
          plt.ylim((0,0.06))
      #plt.ylim((0,1.2*max(y[(24*265):len(y)])))
      plt.ylabel('Mean concentration (mmol N/m3)', fontsize=35)
      plt.xticks(fontsize=35)
      plt.yticks(fontsize=35)
      leg_vec=['Phytoplankton', 'Zooplankton']
      plt.legend(leg_vec,bbox_to_anchor=(1, 1), loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
      pp.savefig()
      plt.close()
    for ji in range(3):
      y=dtB[ji]
      zo=dtZ[ji]
      sel=year*24*365
      sel1=len(y)
      plt.figure(figsize=(15,10), dpi=100)
      plt.plot(np.array(list(range(n_steps)))[sel:sel1]/st,y[sel:sel1], color='black')
      plt.plot(np.array(list(range(n_steps)))[sel:sel1]/st,zo[sel:sel1], color='gray')
      plt.xlabel('Time (days)', fontsize=35)
      if ji==0:
          plt.ylim((0,0.08))
      if ji==1:
          plt.ylim((0,0.1))
      if ji==2:
          plt.ylim((0,0.06))
      plt.ylabel('Mean concentration (mmol N/m3)', fontsize=35)
      plt.xticks(fontsize=35)
      plt.yticks(fontsize=35)
      leg_vec=['Phytoplankton', 'Zooplankton']
      plt.legend(leg_vec,bbox_to_anchor=(1, 1), loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
      pp.savefig()
      plt.close()
    pp.close()
    
  
  plt.figure(figsize=(15,10), dpi=100)
  y =  np.array(follow_B)[0:n_steps]/(len(latis)*len(lonis))
  #if gt=="2":
  #  zo = np.array(follow_Z)[0:n_steps]/(len(latis)*len(lonis))
  k = y[0:len(y)-1]
  l = y[1:len(y)]
  k_l = abs(k-l)
  for u in range(len(k_l)):
    if (k_l[u] > 0.1):
      y[u+1] = y[u]
  plt.plot(np.array(list(range(n_steps)))/st,y, color='black')
  #if gt=="2":
  #  plt.plot(np.array(list(range(n_steps)))/4,zo, color='gray')
  survivors = []
  count=0
  thresh_death=1/float(vref) # death threshold of 1 ind.Vref-1
  #thresh_death=1e-5
  for i in range(n_sp*4):
    y = np.array(follow_B_species[i])[0:n_steps]/(len(latis)*len(lonis))
    k = y[0:len(y)-1]
    l = y[1:len(y)]
    k_l = abs(k-l)
    for u in range(len(k_l)):
      if (k_l[u] > 0.1):
        y[u+1] = y[u]
    
    #plt.plot(np.array(list(range(n_steps)))/2,y, color=current_palette[i])
    if np.mean(np.array(y/Qs[i]))> thresh_death:
      plt.plot(np.array(list(range(n_steps)))/st,y, color=current_palette[count])
      survivors.append(count)
    count += 1
  print(survivors)
  plt.xlabel('Time (days)', fontsize=35)
  #plt.ylim((0,7))
  plt.ylabel('Mean concentration (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  #leg_vec=['total_biomass']+['Diatoms '+str(i) for i in range(int(n_species_tot/4)) if i in survivors]+['Small Eukaryotes '+str(i) for i in range(int(n_species_tot/4), int(n_species_tot/4)*2) if i in survivors]+['Synechococcus '+str(i) for i in range(int(n_species_tot/4)*2, int(n_species_tot/4)*3) if i in survivors]+['Prochlorococcus '+str(i) for i in range(int(n_species_tot/4)*3, int(n_species_tot/4)*4) if i in survivors]
  #leg_vec=['all']+['Diatoms '+str(i) for i in ind_ord[0:(int(n_species_tot/4))] if i in survivors]+['Small Eukaryotes '+str(i) for i in ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)] if i in survivors]+['Synechococcus '+str(i) for i in ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)] if i in survivors]+['Prochlorococcus '+str(i) for i in ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)] if i in survivors]
  leg_vec=['all']+['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))]) if i in survivors]+['Small Eukaryotes '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)]) if i+100 in survivors]+['Synechococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)]) if i+200 in survivors]+['Prochlorococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)]) if i+300 in survivors]
  plt.legend(leg_vec,bbox_to_anchor=(1, 1), loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
  plt.savefig('global_concentrations_'+suffix_pdf)
  plt.close()
  leg_vec1=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))]) if i in survivors]+['Small Eukaryotes '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)]) if i+100 in survivors]+['Synechococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)]) if i+200 in survivors]+['Prochlorococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)]) if i+300 in survivors]
  #leg_vec1=['Diatoms '+str(i) for i in ind_ord[0:(int(n_species_tot/4))] if i in survivors]+['Small Eukaryotes '+str(i) for i in ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)] if i in survivors]+['Synechococcus '+str(i) for i in ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)] if i in survivors]+['Prochlorococcus '+str(i) for i in ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)] if i in survivors]
  
  pp = PdfPages('mumax_Nc_trade_off_coltemp_survivors_'+suffix_pdf)
  plt.figure(figsize=(9,6), dpi=100)
  q=0
  Topts_surv=[]
  for x, y, co, m, counti, To in zip(Nc_ord, mumax_ord, current_palette, Topt_col, ind_ord, Topts):
    markers = []
    if counti in survivors:
      plt.scatter(x, y, color=m)
      Topts_surv=Topts_surv+[round(To,3)]
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.legend(leg_vec1, ncol=4, fontsize=3,markerscale=0.3)#,bbox_to_anchor=(1, 1))#, loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  plt.show()
  plt.savefig('mumax_Nc_trade_off_coltemp_survivors_'+suffix_pdf)
  pp.savefig()
  plt.close()
  with open("topts_ord_"+suffix_txt, "w") as f:
    for to in Topts_surv:
      f.write(str(to))
      f.write(' ')
  pp = PdfPages('mumax_Nc_trade_off_coltemp_survivors_'+suffix_pdf)
  plt.hist(Topts_surv, color='red', bins=Topts_bins)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.ylabel('Number of species', fontsize=35)
  plt.xlabel('Optimal growth temperature', fontsize=35)
  pp.savefig()
  pp.close()
  plt.close()
    
  #print('ok0')  
  def biomass_plots(loc, follow_B_species, year, st, ty):
    if (year > 1):
        ranges_dict = {1:(0,n_steps),2:(0,n_steps) ,3:(365*year*st-1,365*(year+1)*st-2), 4:(365*year*st-1,365*(year+1)*st-2), 5:(365*year*st-1,365*(year+1)*st-2), 6:(365*year*st-1,365*(year+1)*st-2)}
    else:
      ranges_dict = {1:(0,n_steps),2:(0,n_steps) , 3:(0,365*st-2), 4:(0,365*st-2), 5:(0,365*st-2)}
    #ranges_dict = {1:(0,n_steps), 2:(0,n_steps), 3:(0,n_steps), 4:(0,n_steps), 5:(0,n_steps)}
    lims = {1:0, 2:0,3:0 ,4:0.000000001, 5:0}  
    pp = PdfPages('global_concentrations_species_'+ty+'_'+loc+'_'+suffix_pdf)
    #survives = []
    for key in ranges_dict:
      survives = []
      survives1 =[]
      plt.figure(figsize=(15,10), dpi=100)
      plt.subplots_adjust(top=0.75)
      j1= ranges_dict[key][0]
      j2 = ranges_dict[key][1]
      count= 0
      if ty=='phy':
        n_spt=n_sp*4
      else:
        n_spt=1
      for i in range(n_spt):
        #if i == idx:
        #    print('col')
        #    print(idx)
        #    print(ind_ord[idx])
        #    print(current_palette[count])
        #    print(current_palette[i])
        #    print(greens[idx])
        if (loc=='all'):
          den = len(latis)*len(lonis)
        elif (loc=='north' or loc=='south'):
          den = len(latis)*len(lonis)/2
        else:
          den = 16
        #print(j1)
        #print(j2)
        
        if ty=='phy':
          y = np.array(follow_B_species[i])[j1:j2]/(den)
          j1_last=max([0,(365*year*st-1)])#(365*year*st-1)
          j2_last=(365*(year+1)*st-2)
          ylast=np.array(follow_B_species[i])[j1_last:j2_last]/(den)
          #print(len(follow_B_species[i]))
          for jk in range(len(y)):
              ik=1
              while y[jk]<0:
                 y[jk]=y[jk-ik]
                 ik+=1
        else:
          y = np.array(follow_B_species)#[j1:j2]/(den)
          y=y[0]
          #print(i)
          #print(str(loc))
          #print(follow_B_species)
          #print(len(follow_B_species))
          y=y[j1:j2]/den
          for jk in range(len(y)):
              ik=1
              while y[jk]<0:
                 y[jk]=y[jk-ik]
                 ik+=1
          j1_last=max([0,(365*year*st-1)])
          j2_last=(365*(year+1)*st-2)
          ylast=np.array(follow_B_species)[j1_last:j2_last]/(den)
          #print(len(y))
        
        #k = y[0:len(y)-1]
        #l = y[1:len(y)]
        #k_l = abs(k-l)
        #for u in range(len(k_l)):
        #  if (k_l[u] > 0.3):
        #    y[u+1] = y[u]
        
        #if (y[len(y)-1] != 0 and 0 not in y) or (y[len(y)-1] != 0 and key in [1,2,5]):
        #if ty=='zoo':
        #  print('y:')
        #  print(str(loc))
        #  print(y)
        if ty=='phy':
            cond=[int(yval/Qs[i] < thresh_death) for yval in ylast] # check for survival in the last year
            cond_sum=sum(cond)
        else:
            cond_sum=0
        if (cond_sum==0):
          if ty=='zoo':
            plt.plot(np.array(list(range(j1,j2)))/st,y, color='gray')
          else:
            plt.plot(np.array(list(range(j1,j2)))/st,y, color=current_palette[count])
          survives.append(count)
          survives1.append(count)
        count += 1
      plt.xlabel('Time (days)', fontsize=35)
      #plt.ylim((0,5))
      if (key not in [2, 5, 6]):
        plt.yscale('log')
      if key in [3,4]:
          plt.gca().set_ylim(bottom=lims[key])
      if key==6 and loc=='north':
          plt.ylim((0,0.045))
      if key==6 and loc=='south':
          plt.ylim((0, 0.04))
      if key==1 and loc=='north':
          plt.ylim((5e-10,0.1))
      if key==1 and loc=='south':
          plt.ylim((5e-10,0.1))
      plt.ylabel('Mean concentration (mmol N/m3)', fontsize=35)
      tit = 'Area code: ' +loc+ '\n'+ 'Seed: '+  num_exp+'\n'+'Season: ' +season+ '\n'+ 'Velocity field: '+field+ '\n'+ 'Nutrient field: '+nut_field+ '\n'+ 'Temperature field: '+T_field+'\n'+'Light: '+light+ '\n'+'Self shading: '+SS+'\n'+'Transport: '+trsp+'\n'+'Number of species per family: '+n_spe+'\n'+'Biomass of a particle: '+m0
      plt.title(tit)
      plt.xticks(fontsize=35)
      plt.yticks(fontsize=35)
      pp.savefig()
      plt.close()
    plt.figure(figsize=(15,10), dpi=100)
    #plt.plot(0,0, color='white')
    plt.ylim(0, 10)
    plt.xlim(0,10)
    if ty=='phy':
      leg_vec=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))]) if i in survives]+['Small Eukaryotes '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)]) if i+100 in survives]+['Synechococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)]) if i+200 in survives]+['Prochlorococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)]) if i+300 in survives]
      for i in survives:
        plt.scatter(0,0, color=current_palette[i])
    
      plt.legend(leg_vec,bbox_to_anchor=(1, 1), loc='upper right', ncol=4, fontsize=6)
    else:
      leg_vec=['Zooplankton']
      plt.scatter(0,0, color='gray')
      plt.legend(leg_vec,bbox_to_anchor=(1, 1), loc='upper right', ncol=4, fontsize=6)
    #if key in [3,4]:
    #  plt.gca().set_ylim(bottom=lims[key])
    #plt.close()
    pp.savefig()
    pp.close()
    plt.close()
    return survives
  sall=biomass_plots('all', follow_B_species, year, st, 'phy')
  sn=biomass_plots('north', follow_B_species_n, year, st, 'phy')
  ss=biomass_plots('south', follow_B_species_s, year, st, 'phy')
  
  survivors_bis=ss+sn
  survivors_bis = list(set(survivors_bis))
  cosmo=[]
  south_unique=[]
  north_unique=[]
  for i in ind_ord:
    if i in sn and i in ss and i in survivors_bis:
      cosmo.append(i)
    elif i in sn and i not in ss and i in survivors_bis:
      north_unique.append(i)
    elif i not in sn and i in ss and i in survivors_bis:
      south_unique.append(i)

  leg_vec2=['Diatoms '+str(j) for i,j in enumerate(ind_ord[0:(int(n_species_tot/4))]) if i in survivors_bis]+['Small Eukaryotes '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4):(int(n_species_tot/4)*2)]) if i+100 in survivors_bis]+['Synechococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*2:(int(n_species_tot/4)*3)]) if i+200 in survivors_bis]+['Prochlorococcus '+str(j) for i,j in enumerate(ind_ord[int(n_species_tot/4)*3:(int(n_species_tot/4)*4)]) if i+300 in survivors_bis]
  
  for i in range(12):
    data = load_matrix('follow_B/follow_B_species_'+str(i)+'_'+suffix_txt, sep=' ')
    biomass_plots(str(i), data, year, st, 'phy')
    if gt in gt_list:
      dataz = load_matrix('follow_Z/follow_Z_'+str(i)+'_'+suffix_txt, sep=' ')
      biomass_plots(str(i), dataz, year, st, 'zoo')

  plt.figure(figsize=(9,6), dpi=100)
  q=0
  for x, y, co, m, counti in zip(Nc_ord, mumax_ord, current_palette, Topt_ord, ind_ord):
    #markers = []
    if counti in survivors_bis:
      plt.scatter(x, y, color=co, marker=m)
      #mk = mlines.Line2D([], [], color=co, marker=m, linestyle='None',
                          #markersize=300, label=leg_vec1[q])
      #markers.append(mk)
      #q += 1
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.legend(leg_vec2, ncol=4, fontsize=3,markerscale=0.3)#,bbox_to_anchor=(1, 1))#, loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  plt.show()
  plt.savefig('mumax_Nc_trade_off_col_survivors_'+suffix_pdf)
  plt.close()
  
  ppo = PdfPages('mumax_Nc_trade_off_coltemp_survivors_stacked_'+suffix_pdf)
  plt.figure(figsize=(9,6), dpi=100)
  q=0
  Topts_surv_c=[]
  Topts_surv_n=[]
  Topts_surv_s=[]
  for x, y, co, m, counti, To in zip(Nc_ord, mumax_ord, current_palette, Topt_col, ind_ord, Topts):
    ##markers = []
    #choose=[]
    if counti in survivors_bis:
      plt.scatter(x, y, color=m)
      #choose.append(counti)
      if counti in cosmo: 
        Topts_surv_c.append(round(To,3))
      elif counti in south_unique:
        Topts_surv_s.append(round(To,3))
      elif counti in north_unique:
        Topts_surv_n.append(round(To,3))
  Topts_survo=[Topts_surv_c,Topts_surv_s, Topts_surv_n]
  plt.xlim([min(Nc_ord), max(Nc_ord)])
  plt.ylim([min(mumax_ord)-0.1, max(mumax_ord)+0.1])
  plt.legend(leg_vec2, ncol=4, fontsize=3,markerscale=0.3)#,bbox_to_anchor=(1, 1))#, loc='upper right', borderaxespad=0., ncol=4, fontsize=6)
  plt.ylabel('mu_max (/day)', fontsize=35)
  plt.xlabel('Nc (mmol N/m3)', fontsize=35)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.xscale('log')
  #plt.show()
  #plt.savefig('mumax_Nc_trade_off_coltemp_survivors_'+suffix_pdf)
  ppo.savefig()
  plt.close()
  #
  with open("topts_ord_bis_"+suffix_txt, "w") as f:
    for to in Topts_survo:
      for ti in to:
        f.write(str(ti))
        f.write(' ')  
  plt.hist(Topts_survo, color=['green', 'red', 'deepskyblue'], bins=Topts_bins, histtype='bar', stacked=True)
  plt.xticks(fontsize=35)
  plt.yticks(fontsize=35)
  plt.ylabel('Number of species', fontsize=35)
  plt.xlabel('Optimal growth temperature', fontsize=35)
  ppo.savefig()
  ppo.close()
  plt.close()
  
  surv_tots=sn+ss
  surv_tots=np.array(surv_tots)
  surv_tots_unique=np.unique(surv_tots)
  n_survivors = len(surv_tots_unique)
  survivor_file = 'n_survivors_'+suffix_txt
  with open(survivor_file, 'w') as f:
    f.write(str(n_survivors))
    
