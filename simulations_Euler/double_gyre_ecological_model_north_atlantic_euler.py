#!/usr/bin/env python3
import numpy as np
import math as mt
import matplotlib.pyplot as plt
import random
import time
import math as mt
import sys
import multiprocessing
import os
from numba import njit, prange


def load_vector(name, sep):
    with open(name, 'r') as f:
        line =f.readline()
        line =line.rstrip()
        l = [np.float64(num) for num in line.split(sep)]
    f.close()
    return(l)

def write_matrix(mat, name, sep, inc):
    with open(name, inc) as f:
        for row in mat:
            f.write(sep.join(map(str, row)) + '\n')

def write_vector(vec, name, sep, inc):
    with open(name, inc) as f:
        f.write(sep.join(map(str, vec)) + '\n')

@njit
def F(y, t):
    u=np.sqrt(np.power(y,2)+np.power(t,2))-t*np.log((t+np.sqrt(np.power(y,2)+np.power(t,2)))/y)
    return(u)

def Q_grazer(r):
    V=4/3*3.14159*pow(r,3)
    Qz0=pow(10,-0.547+0.9*mt.log10(V))
    Qz1=Qz0*1e-6
    Qz2=Qz1/12
    Qz3=Qz2*16/106
    return(Qz3)


@njit
def calc_grads(Mt, V, U, day, nlon, nlat):

    Mt[:, 0, :] = Mt[:, 2, :]
    Mt[:, nlon+1, :] = Mt[:, nlon-1, :]
    Mt[:, :, 0] = Mt[:, :, 2]
    Mt[:, :, nlat+1] = Mt[:, :, nlat-1]

    gradPy = Mt[:, 2:nlon+2, 1:nlat+1] - Mt[:, 0:nlon, 1:nlat+1]
    UgradP = U[1:nlon+1, 1:nlat+1, day] * gradPy

    gradPx = Mt[:, 1:nlon+1, 2:nlat+2] - Mt[:, 1:nlon+1, 0:nlat]
    VgradP = V[1:nlon+1, 1:nlat+1, day] * gradPx

    gradgradPy = (Mt[:, 2:nlon+2, 1:nlat+1]+ Mt[:, 0:nlon, 1:nlat+1]- 2 * Mt[:, 1:nlon+1, 1:nlat+1])

    gradgradPx = (Mt[:, 1:nlon+1, 2:nlat+2]+ Mt[:, 1:nlon+1, 0:nlat]- 2 * Mt[:, 1:nlon+1, 1:nlat+1])

    return UgradP, VgradP, gradgradPy, gradgradPx

@njit
def advection(M, V, U, day, diff, dt, dx, dy, nlon, nlat):
    size = M.shape[0]

    theta = 0.5

    UgradM, VgradM, gradgradMy, gradgradMx = calc_grads(M, V, U, day, nlon, nlat)

    Mn = np.zeros_like(M)

    Mn[:, 1:nlon+1, 1:nlat+1] = (M[:, 1:nlon+1, 1:nlat+1]+ diff * dt/(dx*dx) * gradgradMx + diff * dt/(dy*dy) * gradgradMy - dt/(2*dx) * UgradM - dt/(2*dy) * VgradM)

    d0 = Mn - M

    UgradM1, VgradM1, gradgradMy1, gradgradMx1 = calc_grads(Mn, V, U, day, nlon, nlat)

    d1 = np.zeros_like(M)

    d1[:, 1:nlon+1, 1:nlat+1] = (diff * dt/(dx*dx) * gradgradMx1 + diff * dt/(dy*dy) * gradgradMy1 - dt/(2*dx) * UgradM1 - dt/(2*dy) * VgradM1)

    M[:, 1:nlon+1, 1:nlat+1] += ( (1-theta) * d0[:, 1:nlon+1, 1:nlat+1] + theta * d1[:, 1:nlon+1, 1:nlat+1])

    return M

@njit
def calc_chl(gr_chl, d_chl, z_mort_chl, Pmt, Chlmt,alpha_l, Rad_mt, theta_max, dt_bio):

    C = Pmt * (106.0 / 16.0) * 12.011
    theta = Chlmt/C
    C_K = np.sum(C, axis=0)

    Chl_K=np.sum(Chlmt, axis=0)
    
    rho_chl = theta_max**2 * gr_chl / (alpha_l * Rad_mt * theta)

    inc_CHL = (gr_chl * C * rho_chl - d_chl * Chlmt) * dt_bio

    # Zooplankton loss
    zoop_m_chl = np.zeros_like(C)
    for i in range(C.shape[0]):
        for j in range(C.shape[1]):
            for k in range(C.shape[2]):
                if C_K[j, k] > 0:
                    zoop_m_chl[i, j, k] = z_mort_chl[i, j, k]*(Chlmt[i, j, k]/C_K[j, k])

    inc_CHL -= zoop_m_chl*dt_bio
    # Remove NaNs
    inc_CHL = np.nan_to_num(inc_CHL, nan=0.0)
    return inc_CHL

# growth
@njit
def growth(Pm,Zm, Nut_mt, Temp_mt, SSD_mt, Rad_mt, MLD_mt, gt, Gtypes, dt_bio):
    # temperature dep
    T_dep = (tauT* np.exp(-AT * (1 / Temp_mt - 1 / TN))* np.exp(-BT * np.power(np.abs(Temp_mt - Topt_mat), bT)))
    
    # light dep
    tau0 = SSD_mt/2
    H = MLD_mt
    J = Rad_mt
    phi = mu_max_mat*tau0/(alpha_l*J)
    Pcont = np.sum(Pm, axis=0)
    #Pcont=np.apply_along_axis(sum,0, Pm)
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
    control_mus = np.empty((gr_mat.shape[1], gr_mat.shape[2]))

    for i in range(gr_mat.shape[1]):
        for j in range(gr_mat.shape[2]):
            control_mus[i, j] = gr_mat[0, i, j]
            for s in range(1, gr_mat.shape[0]):
                gro = gr_mat[s, i, j]
                if gro > control_mus[i, j]:
                    control_mus[i, j] = gro
    
    t_dep=tauT*np.exp(-AT*(1/Temp_mt-1/TN))
    # equilibrium
    net_d=d*t_dep#+g*t_dep*Zstar*holling_2/Nut_mt
    a = Nut_mt
    b=Kc*(control_mus-net_d)
    epsilon=0.01
    for i in range(b.shape[0]):
        for j in range(b.shape[1]):
            b[i, j] = epsilon if b[i, j] < 0 else b[i, j]
    tau = a/b

   
    if gt in Gtypes:
        holling_2=Pcont**2/(kz**2+Pcont**2)
        Pcont_exp = Pcont[None, :, :]

        zoo_term = np.zeros(Pm.shape, dtype=np.float64)
        zoo_term_chl = np.zeros(Pm.shape, dtype=np.float64)
        for i in range(Pm.shape[0]):
            for j in range(Pm.shape[1]):
                for k in range(Pm.shape[2]):
                    if Pcont[j, k] != 0:
                        zoo_term[i, j, k] = (g * t_dep[j, k] * Zm[j, k] *holling_2[j, k] * Pm[i, j, k] /Pcont[j, k])
                        zoo_term_chl[i, j, k]= (g * t_dep[j, k] * Zm[j, k]*(106/16)*12.011*holling_2[j, k])
        ds=Pcont/(tau*Kc)+d*t_dep
        gr = dt_bio*(gr_mat-ds)
        gr_z = dt_bio*(c_z*g*t_dep*holling_2-d_z*t_dep-d_z2*t_dep*Zm)
        gr_chl= gr_mat
        d_chl = ds 
        zoo_mort=zoo_term*dt_bio
        zoo_mort_chl=zoo_term_chl 
    else:

        ds=d*t_dep+Pcont/(tau*Kc)
        gr = dt_bio*(gr_mat-ds)
        gr_z = np.zeros(Pcont.shape, dtype=np.float64)
        gr_chl= gr_mat
        d_chl = ds
        zoo_mort = np.zeros(Pm.shape, dtype=np.float64)
        zoo_mort_chl=np.zeros(Pm.shape, dtype=np.float64)
    return gr, gr_z, gr_chl, d_chl, zoo_mort, zoo_mort_chl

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
    t_type=str(sys.argv[17])
    binit=str(sys.argv[18])
    offset=str(sys.argv[19])
    
    n_years=int(ny)

    Qz=Q_grazer(10)
    suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_euler.txt'
    suffix = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_euler'
    
    if binit!='0.1' and offset=='0':
        suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_init-'+binit+'_euler.txt'
        suffix = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_init-'+binit+'_euler'
    if binit!='0.1' and offset!='0':
        suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_init-'+binit+'_offset-'+offset+'_euler.txt'
        suffix = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_init-'+binit+'_offset-'+offset+'_euler'
    if binit=='0.1' and offset!='0':
        suffix_txt = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_offset-'+offset+'_euler.txt'
        suffix = num_exp+'_'+season+'_'+field+'_'+nut_field+"_"+T_field+'_'+light+'_'+SS+'_'+trsp+'_'+n_spe+'_'+m0+'_'+ny+'_'+CC+'_'+GT+'_'+GR+'_dz2-'+dz2+'_vref'+vref+'_'+t_type+'_offset-'+offset+'_euler'
    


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
        u=np.array(u)
        u=np.reshape(u, (125,145))
        u=np.fliplr(u)
        Nut_mat[:,:,t]=u
    # Load MLD
    MLD_mat=np.zeros((lon.size,lat.size,365))
    for t in range(365):
        u = load_vector('../MLD/MLD_na_'+
                        str(t)+'.txt',
                        sep=' ')
        u=np.array(u)
        u=np.reshape(u, (125,145))
        u=np.fliplr(u)
        MLD_mat[:,:,t]=u

    n_species_tot=400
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
    d_z2 = float(dz2)
    c_z= 0.3
    kz = 0.226
    Kc=1
    theta_max=0.08
    dt_bio=1/24

    Topt=20+abs_zero

    # Phytoplankton matrix initialisation
    mu_max=load_vector('../simulations_IBM/mumax_dutkiewicz_'+num_exp+'.txt', sep=' ')
    Ncs=load_vector('../simulations_IBM/Nc_dutkiewicz_'+num_exp+'.txt', sep=' ')
    Topts=load_vector('../simulations_IBM/Topts_'+num_exp+'.txt', sep=' ')
    Qps=load_vector('../simulations_IBM/Qps_'+num_exp+'.txt', sep=' ')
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
                    P0[k,i,j]=float(binit)/n_species_tot
                    CHL0[k,i,j]=theta_max*(106.0/16.0)*12.011*float(binit)/n_species_tot
                elif k==n_species_tot and GT in gtypes:
                    P0[k,i,j]=c_z*float(binit) # zooplankton
    diff=field.split('K')
    diff=int(diff[1])
    dt_save = 4
    dt_phy = 24
    n_step_save = 365/dt_bio*(n_years-1)
    step_save = int(dt_save/dt_bio)
    start_save=mt.floor(n_step_save)
    print(start_save)
    print(step_save)
    n_step=round(365*86400*n_years/dt)-1
    follow_B=[]
    if GT in gtypes:
        follow_Z=[]
        follow_Z_n=[]
        follow_Z_s=[]
    follow_B_species=[[] for j in range(n_species_tot)]
    follow_B_species_n=[[] for j in range(n_species_tot)]
    follow_B_species_s=[[] for j in range(n_species_tot)]
    print(round(365*86400*n_years/dt)-1)
    

    step_save_f=1000
    t1=0+int(offset)*24
    nlon, nlat =lon.size, lat.size
    
    deaths_day = np.zeros((nlon, nlat), dtype=np.int32)
   
    print(Rad_mat[1:(nlon+1),1:(nlat+1),1], flush=True)
    for t in range(t1, n_step):
        ti=time.perf_counter()
        day=round((t*dt/86400)%364)
        if t==t1:
            P=P0
            CHL=CHL0
        
        Btot=sum(sum(sum(P[0:(n_species_tot),:,:])))
        follow_B.append(Btot)
        if GT in gtypes:
            Ztot=sum(sum(P[n_species_tot,:,:]))
            Ztot_s=sum(sum(P[n_species_tot,:,int((nlat-1)/2):(nlat+1)]))
            Ztot_n=sum(sum(P[n_species_tot,:,1:int((nlat-1)/2)]))
            follow_Z.append(Ztot)
            follow_Z_n.append(Ztot_n)
            follow_Z_s.append(Ztot_s)
        

        for ids in range(n_species_tot):
            Btots=sum(sum(P[ids,:,:]))
            Btots_s=sum(sum(P[ids,:,int((nlat-1)/2):(nlat+1)]))
            Btots_n=sum(sum(P[ids,:,1:int((nlat-1)/2)]))
            follow_B_species[ids].append(Btots)
            follow_B_species_n[ids].append(Btots_n)
            follow_B_species_s[ids].append(Btots_s)


        if t%step_save==1 and t>start_save:
            P1=P[0:(n_species_tot),1:(nlon+1),1:(nlat+1)].reshape((n_species_tot, (nlat)*(nlon)))
            write_matrix(P1, "species_matrices/spec_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')
            CHL1=CHL[0:(n_species_tot),1:(nlon+1),1:(nlat+1)].reshape((n_species_tot,(nlat)*(nlon)))
            write_matrix(CHL1 ,"chl_matrices/chl_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')
            CHL_sum = np.sum(CHL[0:n_species_tot, 1:(nlon+1), 1:(nlat+1)], axis=0)
            write_matrix(CHL_sum,"chl_matrices/chl_sum_"+str(t)+"_"+suffix+".txt",sep=' ',inc='w') 
            if GT in gtypes:
                Z1=P[n_species_tot,1:(nlon+1),1:(nlat+1)].reshape(((nlat)*(nlon)))
                write_vector(Z1 ,"zoop_matrices/zoop_mat_"+str(t)+"_"+suffix+".txt", sep=' ', inc='w')


        Temp_mt=Temp_mat[:,:,day]
        MLD_mt=MLD_mat[:,:,day]
        Nut_mt=Nut_mat[:,:,day]
        Rad_mt=Rad_mat[1:(nlon+1),1:(nlat+1),day]
        SSD_mt=SSD_mat[1:(nlon+1),1:(nlat+1),day]
    
        # current mat
        Pmt=P[0:n_species_tot,1:(nlon+1),1:(nlat+1)]
        Chlmt=CHL[0:n_species_tot,1:(nlon+1),1:(nlat+1)]
        if GT in gtypes:
          Zmt=P[n_species_tot,1:(nlon+1),1:(nlat+1)]
    
        # calculate growth rates
        if GT=='0':
            Zmt=0
        gr, gr_z, gr_chl, d_chl, z_mort, z_mort_chl=growth(Pmt,Zmt, Nut_mt, Temp_mt, SSD_mt, Rad_mt, MLD_mt, GT, gtypes, dt_bio)

        inc_CHL = calc_chl(gr_chl, d_chl, z_mort_chl, Pmt, Chlmt,alpha_l, Rad_mt, theta_max, dt_bio)

        # growth
        P[0:n_species_tot,1:(nlon+1),1:(nlat+1)]=Pmt+gr*Pmt-z_mort
        CHL[0:n_species_tot,1:(nlon+1),1:(nlat+1)]=Chlmt+inc_CHL
        
        
        if GT in gtypes:
            P[n_species_tot,1:(nlon+1),1:(nlat+1)]=Zmt+gr_z*Zmt

        # phyto and zoo advection and difussion
        if t_type=='0':
            P = advection(M=P,V=Vf,U=Uf,day=day,diff=diff,dt=dt,dx=dx,dy=dy,nlon=nlon, nlat=nlat) 
            CHL = advection(M=CHL,V=Vf,U=Uf,day=day,diff=diff,dt=dt,dx=dx,dy=dy,nlon=nlon, nlat=nlat)
        elif t_type=='1':
            if t%dt_phy==0 and t!=0:
                for jo in range(dt_phy):
                    P = advection(M=P,V=Vf,U=Uf,day=day,diff=diff,dt=dt,dx=dx,dy=dy,nlon=nlon, nlat=nlat)
                    CHL = advection(M=CHL,V=Vf,U=Uf,day=day,diff=diff,dt=dt,dx=dx,dy=dy,nlon=nlon, nlat=nlat)
        

        if t>=start_save:
            P_int = P[0:n_species_tot, 1:nlon+1, 1:nlat+1]
            tdeath_mat_int=tdeath_mat[0:n_species_tot, 1:nlon+1, 1:nlat+1]
            
            n_below_tdeath = np.sum((P_int > 0) & (P_int < tdeath_mat_int),axis=0)

            deaths_day += n_below_tdeath

            if (t - start_save + 1) % 24 == 0:
                day = (t - start_save) // 24
                write_matrix(deaths_day,"death_matrices/death_mat_" + str(day) + "_" + suffix + ".txt",sep=' ',inc='w')

                deaths_day[:] = 0
        
        CHL[P[0:n_species_tot,:,:]<tdeath_mat[0:n_species_tot,:,:]]=0
        P[P<tdeath_mat]=0
        P[~np.isfinite(P)]=0
        CHL[~np.isfinite(CHL)]=0

       
        elapsed0 = time.perf_counter() - ti
        if t % 100 == 0:
            nnan=np.sum(np.isnan(CHL))
            nso=np.sum(CHL>0)
            if t==0:
                with open("times_"+suffix_txt, "w") as file:
                    file.write(f"{t} {elapsed0}\n")
                with open("nan_chl_"+suffix_txt, "w") as file:
                    file.write(str(nnan))
                    file.write(' ')
                    file.write(str(nso))
                    file.write("\n")
            else:
                with open("times_"+suffix_txt, "a") as file:
                    file.write(f"{t} {elapsed0}\n")
                with open("nan_chl_"+suffix_txt, "a") as file:
                    file.write(str(nnan))
                    file.write(' ')
                    file.write(str(nso))
                    file.write("\n")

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

