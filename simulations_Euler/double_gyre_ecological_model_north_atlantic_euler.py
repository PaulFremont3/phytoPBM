#!/usr/bin/env python3
import numpy as np
import math as mt
import matplotlib.pyplot as plt
import random
from time import time
import math as mt
import sys
import multiprocessing
import os
from numba import njit, prange

@njit(parallel=True)
def compute_rho_chl(gr_chl, alpha_l, Rad_mt, theta_max, Pmt):
    rho = np.zeros_like(gr_chl, dtype=np.float32)
    for i in prange(gr_chl.shape[0]):
        for j in range(gr_chl.shape[1]):
            for k in range(gr_chl.shape[2]):
                if Pmt[i,j,k] != 0:
                    rho[i,j,k] = (theta_max * gr_chl[i,j,k] / (alpha_l * Rad_mt[j,k]))**0.5
    return rho
#import dask
#from dask.distributed import Client
#import dask.array as da

def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [np.float64(num) for num in line.split(sep)]
    f.close()
    return(l)

#def write_matrix(mat,name, sep, inc):
#    with open(name, inc) as f:
#        for i in range(len(mat)):
#            veco=mat[i]
#            for j in range(len(veco)):
#                f.write(str(veco[j]))
#                f.write(sep)
#            f.write('\n')
#    f.close()
def write_matrix(mat, name, sep, inc):
    with open(name, inc) as f:
        for row in mat:
            f.write(sep.join(map(str, row)) + '\n')

#def write_vector(vec,name, sep, inc):
#    with open(name, inc) as f:
#        for u in vec:
#            f.write(str(u))
#            f.write(sep)
#        f.write('\n')
#    f.close()
def write_vector(vec, name, sep, inc):
    with open(name, inc) as f:
        f.write(sep.join(map(str, vec)) + '\n')

def F(y, t):
    u=np.sqrt(pow(y,2)+pow(t,2))-t*np.log((t+np.sqrt(pow(y,2)+pow(t,2)))/y)
    return(u)

def Q_grazer(r):
    V=4/3*3.14159*pow(r,3)
    Qz0=pow(10,-0.547+0.9*mt.log10(V))
    Qz1=Qz0*1e-6
    Qz2=Qz1/12
    Qz3=Qz2*16/106
    return(Qz3)

# advection and diffusion
def calc_grads(P, V, U):
    P[:,0,:]=P[:,2,:]
    P[:,lon.size+1,:]=P[:,lon.size-1, :]
    P[:,:,0]=P[:,:,2]
    P[:,:,lat.size+1]=P[:,:,lat.size-1]
    
    gradPy=P[:,2:(lon.size+2), 1:(lat.size+1)]-P[:,0:(lon.size), 1:(lat.size+1)]
    UgradP=U[1:(lon.size+1), 1:(lat.size+1),day]*gradPy
    
    gradPx=P[:,1:(lon.size+1), 2:(lat.size+2)]-P[:,1:(lon.size+1), 0:(lat.size)]
    VgradP=V[1:(lon.size+1), 1:(lat.size+1),day]*gradPx
    
    gradgradPy=( P[:,2:(lon.size+2), 1:(lat.size+1)]+P[:,0:(lon.size), 1:(lat.size+1)]
                -2*P[:,1:(lon.size+1),1:(lat.size+1)] )
    #plt.imshow(gradgradPy[0:10,0:10])
    #plt.show()
    gradgradPx=( P[:,1:(lon.size+1), 2:(lat.size+2)]+P[:,1:(lon.size+1), 0:(lat.size)]
                -2*P[:,1:(lon.size+1),1:(lat.size+1)] )
    return UgradP, VgradP, gradgradPy, gradgradPx

def advection(M, V, U, size):
#def advection(args):
#    M, V, U, size=args
    theta=1/2
    UgradM, VgradM, gradgradMy, gradgradMx = calc_grads(P=M, V=V, U=U)

    Mn=np.zeros((size,lon.size+2,lat.size+2))
    Mn[:,1:(lon.size+1),1:(lat.size+1)] = (M[:,1:(lon.size+1),1:(lat.size+1)]+diff*(dt/(dx*dx))*gradgradMx
                                               +diff*(dt/(dy*dy))*gradgradMy
                                               -(dt/(2*dx))*UgradM-(dt/(2*dy))*VgradM )
    d0=np.zeros((size,lon.size+2,lat.size+2))
    d0[:,1:(lon.size+1),1:(lat.size+1)]=( diff*(dt/(dx*dx))*gradgradMx
                                             +diff*(dt/(dy*dy))*gradgradMy
                                             -(dt/(2*dx))*UgradM-(dt/(2*dy))*VgradM )

    UgradM1, VgradM1, gradgradMy1, gradgradMx1 = calc_grads(P=Mn, V=Vf, U=Uf)

    d1=np.zeros((size,lon.size+2,lat.size+2))
    d1[:,1:(lon.size+1),1:(lat.size+1)] = (diff*(dt/(dx*dx))*gradgradMx1+diff*(dt/(dy*dy))*gradgradMy1
                                               -(dt/(2*dx))*UgradM1-(dt/(2*dy))*VgradM1 )

    M[:,1:(lon.size+1),1:(lat.size+1)]= ( M[:,1:(lon.size+1),1:(lat.size+1)]
                                             + (1-theta)*d0[:,1:(lon.size+1),1:(lat.size+1)]
                                             + theta*d1[:,1:(lon.size+1),1:(lat.size+1)] )
    return M


# growth
def growth(Pm,Zm, Nut_mt, Temp_mt, SSD_mt, Rad_mt, MLD_mt, gt, Gtypes):
    # temperature dep
    T_dep = tauT*np.exp(-AT*(1/Temp_mt-1/TN))*np.exp(-BT*pow(abs(Temp_mt-Topt_mat),bT))
    
    # light dep
    tau0 = SSD_mt/2
    H = MLD_mt
    J = Rad_mt
    phi = mu_max_mat*tau0/(alpha_l*J)
    Pcont=np.apply_along_axis(sum,0, Pm)
    k = e_w+e_p*Pcont
    F1=F(phi*np.exp(k*H),tau0)
    F2=F(phi, tau0)
    F3=F(phi*np.exp(k*H),0)
    F4=F(phi, 0)
    L_dep=2*(F1-F2-F3+F4)/(H*k)
    
    # nut dep
    N_dep=Nut_mt/(Nut_mt+Nc_mat)
    
    # find highest growths (for control)
    gr_mat=mu_max_mat*N_dep*L_dep*T_dep
    control_mus=np.apply_along_axis(max,0,gr_mat)
    #control_Ncs=np.array([[ Nc_mat[np.argmax(gr_mat[:,j,i]),j,i] for i in range(lat.size)] 
    #                      for j in range(lon.size)])
    
    t_dep=tauT*np.exp(-AT*(1/Temp_mt-1/TN))
    # equilibrium
    #if gt in Gtypes:
        # equilibirum Pcont=Nut
        #holling_2 = pow(Nut_mt,2)/(pow(kz,2)+pow(Nut_mt,2))
        #Zstar=(g*t_dep*holling_2*c_z-d_z)/d_z2
        #net_d=d*t_dep+g*t_dep*Zm*holling_3
    net_d=d*t_dep#+g*t_dep*Zstar*holling_2/Nut_mt
        #R_star=(control_Ncs*net_d)/(control_mus-net_d)
    a = Nut_mt
        #b =  Kc*(control_mus*Nut_mt/(Nut_mt+control_Ncs)*L_dep*T_dep-net_d)
    b=Kc*(control_mus-net_d)
    epsilon=0.01
    b[b<0]=epsilon
    tau = a/b
    #else:
    #    net_d=d*t_dep
        #R_star=(control_Ncs*net_d)/(control_mus-net_d)
   #     a = Nut_mt#-R_star)
   #     b =  Kc*(control_mus-net_d)
   #     epsilon=0.01
    #    b[b<0]=epsilon
    #    tau = a/b
    
    # growth
    #if gt in Gtypes:
        #holling_3_per_sp=pow(Pm,2)/(kz+pow(Pm,2))
        #holling_3_all=np.array([holling_3 for i in range(n_species_tot)])
        #Zm_all=np.array([Zm for i in range(n_species_tot)])
    #Pm_all=np.array([Pcont for i in range(n_species_tot)])
    #tau_all=np.array([tau for i in range(n_species_tot)])
   
    if gt in Gtypes:
        holling_2=pow(Pcont,2)/(pow(kz,2)+pow(Pcont,2))
        #gs=mu_max_mat*T_dep*L_dep*N_dep
        Pcont_exp = Pcont[None, :, :]
        zoo_term = np.divide(g * t_dep * Zm * holling_2 * Pm,Pcont_exp,out=np.zeros_like(Pm),where=Pcont_exp != 0)
        #zoo_term = g * t_dep * Zm * holling_2*Pm/Pcont
        ds=Pcont/(tau*Kc)+d*t_dep
        #write_matrix(ds, 'ds'+str(t)+'.txt', sep=' ', inc='w')
        gr = dt_bio*(gr_mat-ds)#mu_max_mat*T_dep*L_dep*N_dep-Pcont/(tau*Kc)-d*t_dep-g*t_dep*Zm*holling_3)
        #gr = dt_bio*(mu_max_mat*T_dep*L_dep*N_dep-Pm_all/(tau_all*Kc)-d*t_dep-g*t_dep*Zm_all*holling_3_all)
        gr_z = dt_bio*(c_z*g*t_dep*holling_2-d_z*t_dep-d_z2*t_dep*Zm)
        gr_chl= dt_bio*gr_mat#(mu_max_mat*T_dep*L_dep*N_dep-Pcont/(tau*Kc))
        d_chl = dt_bio*ds#(d*t_dep+g*t_dep*Zm*holling_3)
        zoo_mort=zoo_term*dt_bio
    else:
        #gs=mu_max_mat*T_dep*L_dep*N_dep
        ds=d*t_dep+Pcont/(tau*Kc)
        gr = dt_bio*(gr_mat-ds)#mu_max_mat*T_dep*L_dep*N_dep-Pcont/(tau*Kc)-d*t_dep)
        gr_z =0
        gr_chl= dt_bio*gr_mat#(mu_max_mat*T_dep*L_dep*N_dep-Pcont/(tau*Kc))
        d_chl = dt_bio*ds#(d*t_dep)
        zoo_mort=0*ds
    return gr, gr_z, gr_chl, d_chl, zoo_mort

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
    #n_cores=int(sys.argv[17])
    n_years=int(ny)

    #thresh_death=1.5*1e-5
    Qz=Q_grazer(10)
    suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'_euler.txt'
    suffix = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_vref'+vref+'_'+nytraj+'_euler'
    
    umax=0.15
    umax0=0.15
    wx=1/5.e6
    wy=1/(5.8*1.e6)*2
    w_0 = 1/(250.e3)
    pi=3.14159265

    wt=2*pi/(365*86400.)
    wt0 = wt*365/4
    wt1 = wt*365/(30*2)
    A=umax/(pi*wx)
    A_0 = umax0/(pi*w_0)

    e=0.25*wx
    slon=125
    slat=145
    size_x=5.e6
    size_y=5.8*1.e6
    dx = size_x/(slon)
    dy= size_y/(slat)
    dt=2*pi/wt/(365*24)
    volume_reference=float(vref)/1000 # volume of reference =1m^3 =1000L
    print(dt)

    lon = np.linspace(dx/2, 5.e6-dx/2,slon, dtype=np.float32)
    lat = np.linspace(dy/2, 5.8*1.e6-dy/2, slat, dtype=np.float32)

    time_sim = np.linspace(0, 364*86400, 365, dtype=np.float32)
    [x, y] = np.mgrid[:lon.size, :lat.size]


    # Define arrays U (zonal), V (meridional)  on A-grid
    U = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
    V = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)

    u = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)
    v = np.zeros((lon.size+2,lat.size+2,365), dtype=np.float32)

    north_mat = np.zeros((lon.size,lat.size), dtype=np.float32)
    north_mat[:,int((lat.size-1)/2):lat.size]=1
    south_mat = np.zeros((lon.size,lat.size), dtype=np.float32)
    south_mat[:,0:int((lat.size-1)/2)]=1

    # seasonal solar irradiation and SSD (day length)
    Rad_mat = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)
    SSD_mat = np.zeros((lon.size+2,lat.size+2, 365), dtype=np.float32)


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
        alpha[1:(slon+1),1:(slat+1),t]=j
    f_par=0.43 #fraction of solar radiation of wavelength between 400 and 700 nm
    alb=0.04 #albedo of sea surface
    W=6 #cloud fraction in oktas

    acs=[]

    for t in range(365):
        #large circulation
        U[1:(slon+1),1:(slat+1),t]=-A*pi*wx*np.sin(wx*pi*x*dx)*np.cos(wy*pi*y*dy)
        V[1:(slon+1),1:(slat+1),t]= A*pi*wx*np.cos(wx*pi*x*dx)*np.sin(wy*pi*y*dy)
    
        #small circulation
        u[1:(slon+1),1:(slat+1),t]=(-A_0*pi*w_0*np.sin(w_0*pi*x*dx)*np.cos(w_0*pi*y*dy))*np.cos(wt1*t*dt)
        v[1:(slon+1),1:(slat+1),t]= (A_0*pi*w_0*np.cos(w_0*pi*x*dx)*np.sin(w_0*pi*y*dy))*np.cos(wt1*t*dt)
    
        #day length
        N= 0.133*np.arccos(-np.tan(lat_deg*pi/180)*np.tan(delta[t]*pi/180))*180/pi
        if (t<90 or t>90*3):
            N[np.isnan(N)]=0
        else:
            N[np.isnan(N)]=24
        cosine_effect=np.cos(alpha[1:(slon+1),1:(slat+1),t]*pi/180)
        Cfac=1-0.0775*W+0.0019*(90-alpha[1:(slon+1),1:(slat+1),t]) # effect of clouds on atmospheric transmission
    
        # Radiation and SSD
        Rad_mat[1:(slon+1),1:(slat+1),t]=I0[t]*cosine_effect*f_par*(1-alb)*Cfac
        SSD_mat[1:(slon+1),1:(slat+1),t]=np.array(N)/24

    Uf=U+u
    Vf=V+v

    print('ok0')
    # load temperature
    abs_zero=273.15
    Temp_mat=np.zeros((lon.size,lat.size,365))
    for t in range(365):
        u = load_vector('../Temperature/Temp_field'+T_field+'/Temp_field'+T_field+'_'+str(t)+'.txt', sep=' ')
        u=np.array(u)
        u=np.reshape(u, (125,145))
        u=np.fliplr(u)
        #print(u.shape)
        Temp_mat[:,:,t]=u+abs_zero
    # Load nutrients
    Nut_mat=np.zeros((lon.size,lat.size,365))
    for t in range(365):
        u = load_vector('../Nutrients/Nutrients'+nut_field+season+'/Nut_field'+nut_field+season+'_'+
                        str(t)+'.txt',
                        sep=' ')
        #print(u)
        u=np.array(u)
        u=np.reshape(u, (125,145))
        u=np.fliplr(u)
        #print(u.shape)
        Nut_mat[:,:,t]=u
        #Nut_mat[Nut_mat==0]=0.00000000001 
    # Load MLD
    MLD_mat=np.zeros((lon.size,lat.size,365))
    for t in range(365):
        u = load_vector('../MLD/MLD_na_'+
                        str(t)+'.txt',
                        sep=' ')
        u=np.array(u)
        u=np.reshape(u, (125,145))
        u=np.fliplr(u)
        #print(u.shape)
        MLD_mat[:,:,t]=u

    #initialization
    e_w=0.03
    e_p=0.04
    alpha_l=0.1
    tauT = 0.8
    bT=4
    AT=4000
    BT=0.0003
    TN=293.15
    d = 0.1
    g = float(GR)
    print(g)
    d_z = 0.067
    d_z2 = 1.5
    c_z= 0.3
    kz = 0.226
    Kc=1
    theta_max=0.04
    dt_bio=1/24

    Topt=20+abs_zero

    n_species_tot=400
    # Phytoplankton matrix initialisation
    mu_max=load_vector('../simulations_10/mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
    Ncs=load_vector('../simulations_10/Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
    Topts=load_vector('../simulations_10/Topts_'+num_exp+'.txt', sep=' ')
    Qps=load_vector('../simulations_10/Qps_'+num_exp+'.txt', sep=' ')
    gtypes=['2', '3', '4', '5', '6']
    if GT in gtypes:
        Qps.append(0)

    mu_max_mat=np.array([mu*np.ones((lon.size, lat.size)) for mu in mu_max])
    Nc_mat=np.array([Nc*np.ones((lon.size, lat.size)) for Nc in Ncs])
    Topt_mat=np.array([To*np.ones((lon.size, lat.size)) for To in Topts])
    Qps_mat=np.array([Qp*np.ones((lon.size+2, lat.size+2))  for Qp in Qps])
    Qps_mat[:,0,:]=0
    Qps_mat[:,:,0]=0
    Qps_mat[:,lon.size+1,:]=0
    Qps_mat[:,:,lat.size+1]=0
    tdeath_mat=Qps_mat/volume_reference

    # initial conditions
    #if GT in gtypes:
    #    P0= np.zeros((n_species_tot+2,lon.size+2,lat.size+2), dtype=np.float32)
    #    tot_s=n_species_tot+2
    #else:
    if GT in gtypes:
        P0= np.zeros((n_species_tot+1,lon.size+2,lat.size+2), dtype=np.float32)
        tot_s=n_species_tot+1
        CHL0=np.zeros((n_species_tot,lon.size+2,lat.size+2), dtype=np.float32)
    else:
        P0= np.zeros((n_species_tot,lon.size+2,lat.size+2), dtype=np.float32)
        tot_s=n_species_tot
        CHL0=np.zeros((n_species_tot,lon.size+2,lat.size+2), dtype=np.float32)

    for k in range(tot_s):
        for i in range(1,lon.size+1):
            for j in range(1,lat.size+1):
                if k < n_species_tot:
                    P0[k,i,j]=0.1/n_species_tot
                    CHL0[k,i,j]=theta_max*(106/16)*12.011*0.1/n_species_tot
                elif k==n_species_tot and GT in gtypes:
                    P0[k,i,j]=c_z*0.1 # zooplankton
                #elif  k==n_species_tot+1 and GT in gtypes:
                #    P0[k,i,j]=theta_max*(106/16)*12.011*0.1/n_species_tot # convert to chl
                #elif  k==n_species_tot and GT not in gtypes:
                #    P0[k,i,j]=theta_max*(106/16)*12.011*0.1#/n_species_tot # convert to chl
    diff=field.split('K')
    diff=int(diff[1])
    #theta=1/2
    dt_save = 4
    n_step_save = 365/dt_bio*(n_years-1)
    step_save = int(dt_save/dt_bio)
    start_save=mt.floor(n_step_save)
    print(start_save)
    print(step_save)
    n_step=round(365*86400*n_years/dt)-1
    follow_B=[]#np.zeros(n_step)
    if GT in gtypes:
        follow_Z=[]
        follow_Z_n=[]#np.zeros(n_step)
        follow_Z_s=[]#np.zeros(n_step)
    follow_B_species=[[] for j in range(n_species_tot)]
    follow_B_species_n=[[] for j in range(n_species_tot)]#np.zeros((n_species_tot, n_step))#[np.zeros(n_step) for j in range(n_species_tot)]
    follow_B_species_s=[[] for j in range(n_species_tot)]#np.zeros((n_species_tot, n_step))#[np.zeros(n_step) for j in range(n_species_tot)]
    #print('ok1')
    print(round(365*86400*n_years/dt)-1)
    
    #files=['follow_B_'+suffix_txt, 'follow_Z_'+suffix_txt, 'follow_Z_n_'+suffix_txt, 'follow_Z_s_'+suffix_txt, 'follow_B/follow_B_species_'+suffix_txt, 'follow_B/follow_B_species_n_'+suffix_txt, 'follow_B/follow_B_species_s_'+suffix_txt]
    #for file_path in files:
    #    if os.path.exists(file_path):
    #        os.remove(file_path)

    step_save_f=1000

    #t1=time()
    for t in range(n_step):
        ti=time()
        day=round((t*dt/86400)%364)
        if t==0:
            P=P0
            CHL=CHL0
        
        Btot=sum(sum(sum(P[0:(n_species_tot),:,:])))
        follow_B.append(Btot)
        if GT in gtypes:
            Ztot=sum(sum(P[n_species_tot,:,:]))
            Ztot_s=sum(sum(P[n_species_tot,:,int((lat.size-1)/2):(lat.size+1)]))
            Ztot_n=sum(sum(P[n_species_tot,:,1:int((lat.size-1)/2)]))
            follow_Z.append(Ztot)
            follow_Z_n.append(Ztot_n)
            follow_Z_s.append(Ztot_s)
        

        for ids in range(n_species_tot):
            Btots=sum(sum(P[ids,:,:]))
            Btots_s=sum(sum(P[ids,:,int((lat.size-1)/2):(lat.size+1)]))
            Btots_n=sum(sum(P[ids,:,1:int((lat.size-1)/2)]))
            follow_B_species[ids].append(Btots)
            follow_B_species_n[ids].append(Btots_n)
            follow_B_species_s[ids].append(Btots_s)

        #print(t)
        #print(t%step_save)
        if t%step_save==1 and t>start_save:
            P1=P[0:(n_species_tot),1:(lon.size+1),1:(lat.size+1)].reshape((n_species_tot, (lat.size)*(lon.size)))
            write_matrix(P1, "species_matrices/spec_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')
            CHL1=CHL[0:(n_species_tot),1:(lon.size+1),1:(lat.size+1)].reshape((n_species_tot,(lat.size)*(lon.size)))
            write_matrix(CHL1 ,"chl_matrices/chl_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')
            if GT in gtypes:
                Z1=P[n_species_tot,1:(lon.size+1),1:(lat.size+1)].reshape(((lat.size)*(lon.size)))
                write_vector(Z1 ,"zoop_matrices/zoop_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')
            #print(day)
        # env

        Temp_mt=Temp_mat[:,:,day]
        MLD_mt=MLD_mat[:,:,day]
        Nut_mt=Nut_mat[:,:,day]
        Rad_mt=Rad_mat[1:(lon.size+1),1:(lat.size+1),day]
        SSD_mt=SSD_mat[1:(lon.size+1),1:(lat.size+1),day]
    
        # current mat
        Pmt=P[0:n_species_tot,1:(lon.size+1),1:(lat.size+1)]
        Chlmt=CHL[0:n_species_tot,1:(lon.size+1),1:(lat.size+1)]
        if GT in gtypes:
          Zmt=P[n_species_tot,1:(lon.size+1),1:(lat.size+1)]
    
        # calculate growth rates
        if GT=='0':
            Zmt=0
        #if n_cores==1:
        gr, gr_z, gr_chl, d_chl, z_mort=growth(Pmt,Zmt, Nut_mt, Temp_mt, SSD_mt, Rad_mt, MLD_mt, GT, gtypes)
        #else:
        #    client = Client(n_workers=n_cores, threads_per_worker=1, memory_limit="4GB")
##
 #           Pm_dask = da.from_array(Pmt, chunks=(200, lon.size, lat.size))
 #           gr_future = growth(Pm_dask, Zmt, Nut_mt, Temp_mt, SSD_mt, Rad_mt, MLD_mt, GT, gtypes)
#
            # Compute the results in parallel
#            result = dask.compute(gr_future)
#            gr, gr_z, gr_chl, d_chl = result[0] 
            # Close the Dask client
#            client.close()

        #write_matrix(z_mort, 'z_mort'+str(t)+'.txt', sep=' ', inc='w')
        # growth
        P[0:n_species_tot,1:(lon.size+1),1:(lat.size+1)]=Pmt+gr*Pmt-z_mort
        #rho_chl=np.sqrt(theta_max*gr_chl/(alpha_l*Rad_mt))
        
        #rho_chl = np.zeros_like(gr_chl, dtype=np.float32)  # initialize
        #mask = Pmt != 0
        #np.divide(theta_max * gr_chl,alpha_l * Rad_mt,out=rho_chl,where=mask)
        #np.sqrt(rho_chl, out=rho_chl, where=mask)
        
        #rho_chl=compute_rho_chl(gr_chl, alpha_l, Rad_mt, theta_max, Pmt)
        #rho_chl = np.empty_like(gr_chl)
        #np.divide(theta_max * gr_chl, alpha_l * Rad_mt, out=rho_chl)
        #np.divide(theta_max * gr_chl, Rad_mt[None, :, :], out=rho_chl)
        #np.sqrt(rho_chl, out=rho_chl)
        
        #C=Pmt*(106/16)*12.011
        #inc_CHL=gr_chl*C*rho_chl-d_chl*Chlmt
        #zoop_m_chl=np.divide(z_mort * Chlmt, C, out=np.zeros_like(C),where=C > 0)
        #inc_CHL -= zoop_m_chl
        #inc_CHL[np.isnan(inc_CHL)]=0
        #inc_CHL=(gr_chl*Pmt*(106/16)*12.011*theta_max/(alpha_l*Rad_mt)-d_chl*Chlmt)
        
        #write_matrix(gr, 'gr_'+str(t)+'.txt', sep=' ', inc='w')
        #write_matrix(z_mort, 'z_mort_'+str(t)+'.txt', sep=' ', inc='w')
        #write_matrix(rho_chl, 'rho_CHL_'+str(t)+'.txt', sep=' ', inc='w')
        #write_matrix(C, 'C_CHL_'+str(t)+'.txt', sep=' ', inc='w')
        #write_matrix(gr_chl, 'gr_CHL_'+str(t)+'.txt', sep=' ', inc='w')
        #CHL[0:n_species_tot,1:(lon.size+1),1:(lat.size+1)]=Chlmt+inc_CHL
        if GT in gtypes:
            P[n_species_tot,1:(lon.size+1),1:(lat.size+1)]=Zmt+gr_z*Zmt
            #sum_inc_CHL=np.sum(inc_CHL, axis=0)
        
        with open('test.txt', 'a') as f:
            f.write(str(follow_B[t]))
            f.write(' ')

        #with open('test.txt', 'w') as f:
        #    f.write(str(follow_B[t]))

        # phyto and zoo advection and difussion
        #if n_cores==1:
        P=advection(M=P, V=Vf, U=Uf, size=tot_s)
        #CHL=advection(M=CHL, V=Vf, U=Uf, size=n_species_tot)
        #else:
            # Define the tasks
            #tasks = [
            #    (P, Vf, Uf, tot_s),       # First advection call
            #    (CHL, Vf, Uf, n_species_tot)  # Second advection call
            #]

            # Create a multiprocessing pool
            #with multiprocessing.Pool(processes=2) as pool:  # Adjust '2' to your available cores
            #    result = pool.map(advection, tasks)
            #P, CHL=result
            # Initialize Dask client
         #   client = Client(n_workers=n_cores, threads_per_worker=1, memory_limit="4GB")

            # Convert P and CHL into Dask arrays with appropriate chunk sizes
            # Assume chunks are suitable for your computation (adjust chunk size as needed)
          #  P_dask = da.from_array(P, chunks=(20,lon.size+2,lat.size+2))  # Chunks along the first dimension
          #  CHL_dask = da.from_array(CHL, chunks=(20, lon.size+2,lat.size+2))  # Adjust if needed

            # Create delayed tasks using Dask arrays for parallel computation
           # P_future = dask.delayed(advection)(P_dask, Vf, Uf, tot_s)
           # CHL_future = dask.delayed(advection)(CHL_dask, Vf, Uf, n_species_tot)

            # Persist intermediate results to avoid recomputation
            #P_future, CHL_future = dask.compute(P_future.persist(), CHL_future.persist())

            # Final computation
           # P, CHL = dask.compute(P_future, CHL_future)

            # Close the Dask client
           # client.close()
            
        P[P<tdeath_mat]=0
        P[np.isnan(P)]=0
        #if GT=='0':
        #    CHL[P<tdeath_mat]=0
        #else:
        #    CHL[P[0:n_species_tot,:,:]<tdeath_mat[0:n_species_tot,:,:]]=0
        
        #if t%step_save_f==0 and t>0 or t==(n_step-1): # write every 1000 stap and at last step
        #    write_vector(follow_B, 'follow_B_'+suffix_txt, sep=' ', inc='a')
        #    if GT in gtypes:
        #        write_vector(follow_Z, 'follow_Z_'+suffix_txt, sep=' ', inc='a')
        #        write_vector(follow_Z_n, 'follow_Z_n_'+suffix_txt, sep=' ', inc='a')
        #        write_vector(follow_Z_s, 'follow_Z_s_'+suffix_txt, sep=' ', inc='a')
        #    follow_B_species=list(zip(*follow_B_species))#np.array(follow_B_species)
        #    follow_B_species_n=list(zip(*follow_B_species_n))#np.array(follow_B_species_n)
        #    follow_B_species_s=list(zip(*follow_B_species_s))#np.array(follow_B_species_s)

        #    write_matrix(follow_B_species, 'follow_B/follow_B_species_'+suffix_txt, sep=' ', inc='a')
        #    write_matrix(follow_B_species_n, 'follow_B/follow_B_species_n_'+suffix_txt, sep=' ', inc='a')
        #    write_matrix(follow_B_species_s, 'follow_B/follow_B_species_s_'+suffix_txt, sep=' ', inc='a')
            
        #    follow_B.clear()
        #    if GT in gtypes:
        #        follow_Z.clear()
        #        follow_Z_n.clear()
        #        follow_Z_s.clear()
#
#            remain_steps=n_step-t
#            size_n=min([step_save_f, remain_steps])
#            follow_B_species=[[] for j in range(size_n)]
#            follow_B_species_n=[[] for j in range(size_n)]#np.zeros((n_species_tot, n_step))#[np.zeros(n_step) for j in range(n_species_tot)]
#            follow_B_species_s=[[] for j in range(size_n)]
    #Pdead=np.where(P<thresh_death, 0,1)
  #P=P*Pdead
        t2=time()
        #with open("times__"+suffix_txt, "w") as file:
        #    file.write(str(t2-ti)+' '+str(t))
    write_vector(follow_B, 'follow_B_'+suffix_txt, sep=' ', inc='w')
    if GT in gtypes:
        write_vector(follow_Z, 'follow_Z_'+suffix_txt, sep=' ', inc='w')
        write_vector(follow_Z_n, 'follow_Z_n_'+suffix_txt, sep=' ', inc='w')
        write_vector(follow_Z_s, 'follow_Z_s_'+suffix_txt, sep=' ', inc='w')
    follow_B_species=np.array(follow_B_species)
    follow_B_species_n=np.array(follow_B_species_n)
    follow_B_species_s=np.array(follow_B_species_s)
    
    write_matrix(follow_B_species, 'follow_B/follow_B_species_'+suffix_txt, sep=' ', inc='w')
    write_matrix(follow_B_species_n, 'follow_B/follow_B_species_n_'+suffix_txt, sep=' ', inc='w')
    write_matrix(follow_B_species_s, 'follow_B/follow_B_species_s_'+suffix_txt, sep=' ', inc='w')

