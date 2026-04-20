// Written by Paul Fremont
#include <fstream>
#include <vector>
#include <cstdlib>
#include <iostream>
#include <map>
#include <algorithm>
#include <iterator>
#include <random>
#include <cstring>
#include <string>
#include <set>
#include <omp.h>
#include <cmath>
#include <netcdf>
#include <chrono>
#include <iostream> 
#include <sstream>
#include <mpi.h>
#include "robin_hood.h"
#include "functions.h"

using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;
typedef vector<double>   vec;
typedef vector<float>   vec_f;
typedef vector<int>   vec_i;
typedef vector<string>   vec_s;

int main(int argc, char *argv[]) {
	// input parameters
	string field;
	if (string(argv[2]) == "1"){
		field += "";
	} else{
		field += argv[2];
	}
	cout << field << endl;
	string season;
        if (string(argv[4]) == "1"){
                season += "";
        } else{
                season += argv[4];
        }
	string N_traj= argv[5];
	string nut_field;
	if (string(argv[7]) == "1"){
                nut_field += "";
        } else{
                nut_field += argv[7];
        }
	string light = argv[8];	
	int L_lim = stoi(light);
	cout << season << endl;
	string it_0="0";

	string self_shade =  argv[9];
        int SS_lim = stoi(self_shade);
	
	string transport = argv[10];
        const int Trsprt = stoi(transport);
	
	string T_field= argv[6];

	string CCap = argv[13];
        const int CC = stoi(CCap);	
	
	string GT = argv[14]; //grazing type 0=no grazing, 1=total phyto approx, 2=generalist grazer
	cout << "Grazing type:"<<endl;
	cout << GT << endl;
	
	string GR = argv[15];
	double grate=stod(GR); // grazing rate

	string vref=argv[16]; // volume of reference in L
	double volume_reference=stod(vref);
	volume_reference=volume_reference/1000; // volume of reference=1000L (1 m^3) for volume_reference=1
	cout << "volume reference (m^3)" <<endl;
	cout << volume_reference << endl;
	cout << grate << endl;

    string nytraj = argv[17]; // number of years trajectories
	cout << nytraj << endl;

	string tot_trajo= argv[18];
	const int tot_trajs = stoi(tot_trajo);
	vec_f lat_traj0;
    vec_f lon_traj0;
    vec_i ke_traj0;
	// read trajectory file
	if (tot_trajs==1){ 
		// read single large .nc for simulation with large number of particles
	  read_trajectory_file(field, N_traj, it_0, lat_traj0, lon_traj0, ke_traj0);
	} else{
		// read multiple trajectory files for simulation with low number of particles
	  for (int i=0; i<tot_trajs; ++i){
              string setx=to_string(i);
              vec lat_traj1 = read_nc_day("lat", field , N_traj, it_0, "set"+setx, nytraj);
              vec lon_traj1 = read_nc_day("lon", field , N_traj, it_0, "set"+setx, nytraj);
              vec_i ke_traj1 = read_nc_day_i("key", field , N_traj, it_0, "set"+setx, nytraj);
              lat_traj0.insert( lat_traj0.end(), lat_traj1.begin(), lat_traj1.end() );
              lon_traj0.insert( lon_traj0.end(), lon_traj1.begin(), lon_traj1.end() );
              ke_traj0.insert( ke_traj0.end(), ke_traj1.begin(), ke_traj1.end() );
          }
	}
	


	cout << "Number of trajs"<< endl;
	const int n_trajs_tot=lat_traj0.size();
	cout<< n_trajs_tot<< endl;	
	string n_sp = argv[11];
	const int n_species = stoi(n_sp);

	vec Vs_dia;
	vec Vs_euk;
	vec Vs_syne;
	vec Vs_pico;
	vec mumax_dia;
	vec mumax_euk;
	vec mumax_syne;
	vec mumax_pico;
	vec Qns_dia;
        vec Qns_euk;
        vec Qns_syne;
        vec Qns_pico;

	const double a_diatom =3.9;
	const double a_euk =1.4;
	const double a_cyano=0.9;
	const double b =-0.08;
	const double b_cyano =0.08;
	
	// phototsynthesis parameters 
	// alpha is the affinity to light  in d-1.(W/m-2)-1 see Geider 1997 Stawiarski 2017
	const double alpha_diatom = 0.1;
	const double alpha_euk = 0.1;
	const double alpha_syne = 0.1;
	const double alpha_pico = 0.1;

	vector<double> alph_dias(n_species, alpha_diatom);
	vector<double> alph_euks(n_species, alpha_euk);
	vector<double> alph_synes(n_species, alpha_syne);
	vector<double> alph_picos(n_species, alpha_pico);
	vec alpha_all;	
	alpha_all.insert(alpha_all.end(), alph_dias.begin(), alph_dias.end());
        alpha_all.insert(alpha_all.end(), alph_euks.begin(), alph_euks.end());
        alpha_all.insert(alpha_all.end(), alph_synes.begin(), alph_synes.end());
        alpha_all.insert(alpha_all.end(), alph_picos.begin(), alph_picos.end());
	
	//water light absorption coefficient (m-1) Fasham et al. 1990
	const double e_w=0.03;
	//phytoplankton light absorption coefficient (m2(mmolN)-1) Fasham et al. 1990
	const double e_p=0.04;

	// seed 
	default_random_engine generator;
	string se;
        se += argv[1];
	cout << "seed:" << endl;
	cout << se << endl;

	// mmolN of a superindividual => 1 superindividual with B=m0/S represents m0/S mmolN/m^2
	string m0_s = argv[12];
	const double m0 = stod(m0_s);
	cout << "m0:"+m0_s << endl;
	//10000000000.0 for _na_woa18, 1000000000.0 for other fields;
	int m0_i = (int)m0;
	string m0_si = to_string(m0_i);

	string ny;
        ny += argv[3];

	// simulation suffix (=simulation identificator)
	string suffix = se+"_"+season+"_"+field+"_"+nut_field+"_"+T_field+"_"+light+"_"+self_shade+"_"+transport+'_'+n_sp+'_'+m0_si+'_'+ny+'_'+CCap+'_'+GT+'_'+GR+"_vref"+vref+"_"+nytraj;
    // seed    
	int seed_r = stoi(se);
        generator.seed(seed_r);	

	// generate traits of the 400 species
	uniform_real_distribution<double> distribution_d(2.0,6.0);
	uniform_real_distribution<double> distribution_e(0.6,5.0);
	uniform_real_distribution<double> distribution_s(-0.2,2.0);
	uniform_real_distribution<double> distribution_p(-1.0,1.0);	
	for (int i=0; i<n_species; ++i) {
		double d = distribution_d(generator);
		double e = distribution_e(generator);
		double sy = distribution_s(generator);
		double p = distribution_p(generator);
		Vs_dia.push_back(exp(d*log(10.0)));
		Vs_euk.push_back(exp(e*log(10.0)));
		Vs_syne.push_back(exp(sy*log(10.0)));
		Vs_pico.push_back(exp(p*log(10.0)));
		//ward
	//	mumax_dia.push_back(a_diatom*pow(Vs_dia[i], b));
//		mumax_euk.push_back(a_euk*pow(Vs_euk[i], b));
//		mumax_syne.push_back(a_syne*pow(Vs_syne[i], b));
//		mumax_pico.push_back(a_pico*pow(Vs_pico[i], b));
	//	dutkiewicz
		mumax_dia.push_back(a_diatom*pow(Vs_dia[i], b));
		mumax_euk.push_back(a_euk*pow(Vs_euk[i], b));
		mumax_syne.push_back(a_cyano*pow(Vs_syne[i], b_cyano));
		mumax_pico.push_back(a_cyano*pow(Vs_pico[i], b_cyano));
		
		auto Q_dia=Qn_diatom(Vs_dia[i]);
		auto Q_euk=Qn_euk(Vs_euk[i]);
		auto Q_syne=Qn_cyano(Vs_syne[i]);
                auto Q_pico=Qn_cyano(Vs_pico[i]);
		Qns_dia.push_back(Q_dia);
		Qns_euk.push_back(Q_euk);
		Qns_syne.push_back(Q_syne);
                Qns_pico.push_back(Q_pico);
	}

	vec Vs_all;
	vec mumax_all;
	vec Qns_all;

	Vs_all.insert(Vs_all.end(), Vs_dia.begin(), Vs_dia.end());
	Vs_all.insert(Vs_all.end(), Vs_euk.begin(), Vs_euk.end());
	Vs_all.insert(Vs_all.end(), Vs_syne.begin(), Vs_syne.end());
	Vs_all.insert(Vs_all.end(), Vs_pico.begin(), Vs_pico.end());
	mumax_all.insert(mumax_all.end(), mumax_dia.begin(), mumax_dia.end());
	mumax_all.insert(mumax_all.end(), mumax_euk.begin(), mumax_euk.end());
	mumax_all.insert(mumax_all.end(), mumax_syne.begin(), mumax_syne.end());
	mumax_all.insert(mumax_all.end(), mumax_pico.begin(), mumax_pico.end());
	Qns_all.insert(Qns_all.end(), Qns_dia.begin(), Qns_dia.end());
        Qns_all.insert(Qns_all.end(), Qns_euk.begin(), Qns_euk.end());
        Qns_all.insert(Qns_all.end(), Qns_syne.begin(), Qns_syne.end());
        Qns_all.insert(Qns_all.end(), Qns_pico.begin(), Qns_pico.end());
	
	
	
	
	const double aK = 0.17;
	const double bK = 0.27;
	const double aQ = 0.07;
	const double bQ = -0.17;
	const double aVmax = 0.51;
	const double bVmax = -0.27;
	vec K;
	vec Qmin;
	vec Vmax;
	vec Nc_all;
	const int n_species_tot=Vs_all.size();
        double n_species_tot1=(double) n_species_tot;
	for (int i=0; i<n_species_tot; ++i) {
		K.push_back(aK*pow(Vs_all[i], bK));
		Qmin.push_back(aQ*pow(Vs_all[i], bQ));
		Vmax.push_back(aVmax*pow(Vs_all[i], bVmax));
		Nc_all.push_back(K[i]*mumax_all[i]*Qmin[i]/Vmax[i]);
	}
	ofstream file_V;
        file_V.open("Vs_"+se+".txt");
        for (int i=0; i<Vs_all.size(); ++i){
                file_V << Vs_all[i];
		file_V << " ";
        }
        file_V.close();
	
	ofstream file_mu;
        file_mu.open("mumax_dutkiewicz_"+se+".txt");
        for (int i=0; i<mumax_all.size(); ++i){
                file_mu << mumax_all[i];
		file_mu << " ";
        }
        file_mu.close();
	
	ofstream file_Nc;
        file_Nc.open("Nc_dutkiewicz_"+se+".txt");
        for (int i=0; i<Nc_all.size(); ++i){
                file_Nc << Nc_all[i];
		file_Nc << " ";
        }
        file_Nc.close();

	ofstream file_Qp;
        file_Qp.open("Qps_"+se+".txt");
        for (int i=0; i<Qns_all.size(); ++i){
                file_Qp << Qns_all[i];
                file_Qp << " ";
        }
        file_Qp.close();
	
	//parameters for temperature dependency
        const double abs_zero = 273.15;
        const double tauT = 0.8;
        const int bT=4;
        const int AT=4000;
        const double BT=0.0003;
        const double TN=293.15;
	vec T_opts;
	vec ten_temp_opts;
	double TO=271.15;
	int n_norm=10;
	for (int k=0; k<n_norm; ++k){
		cout << TO << endl;
		ten_temp_opts.push_back(TO);
		TO+=4;
	}
	// T optimums
	uniform_int_distribution<int> distribution_Top(0,9);
        for (int i=0; i<n_species_tot; ++i) {
		int top = distribution_Top(generator);
                T_opts.push_back(ten_temp_opts[top]);
	}
	ofstream file_Topts;
        file_Topts.open("Topts_"+se+".txt");
        for (int i=0; i<T_opts.size(); ++i){
                file_Topts << T_opts[i];
                file_Topts << " ";
        }
        file_Topts.close();	

	
	double sum_Nc=0.0;
	double sum_mu=0.0;
	for (int i=0; i <Nc_all.size(); ++i){
		sum_Nc += Nc_all[i];
		sum_mu += mumax_all[i];
	}	
	
	// for the grid partitioning
	const int lenlo0=31;
	const int lenlt0=36;
	double step0 = 5*pow(10.0, 6)/(lenlo0);

	// grid size
	const int lenlo1=125;
        const int lenlt1=145;
        double step1 = 5*pow(10.0, 6)/(lenlo1);
	double step= step1;

	// unique indices of carrying capacity grid points
	vec_i ke_unique;
	int co=0;
	for (int i=0; i <lenlt1; ++i){
		for (int j=0; j <lenlo1; ++j){
			ke_unique.push_back(co);
			co++;
		}
	}
	// integration parameters
	cout<< "ok0" <<endl;
        const int n_years = stoi(ny); // number of years
        const double dt_bio = 0.04166666666666666; //1 hour biological time step
        const int dt_phy = 1; // physical time step (trajectory update= 1 day^-1)
	const int dt_save = 4; // save output time step (4 days)
        const double step_ph = 24; // number of step of dt_phy (1 day)
        const int step_phy = (int)step_ph;
	const double step_sa = 96; // number of step of dt_save (4 days)
        const int step_save = (int)step_sa;
        const double n_step = 365*24*n_years-2.0; // total number of steps
        int n_steps = (int)n_step;
	const double n_step_save = 365/dt_bio*(n_years-1); // setp at which simulation starts to save model output
	int start_save=floor(n_step_save);
        cout << "Number of steps:" << endl;
	cout << n_steps << '\n';
	cout << "Number of step at which species_matrices are starting to be saved:" << endl;
	cout << start_save << '\n';
        cout << "Physical time step:" << '\n';
        cout << dt_phy << '\n';
	cout << "Save matrix time step" << '\n';
	cout << dt_save << '\n';
	cout << "Biological time step:" << '\n';
        cout << dt_bio << '\n';
	
	const double B_init = 0.1/n_species_tot;
	double d = 0.1;
	cout << "death rate" << '\n';
	cout << d << '\n';
	double g = grate; //grazing rate
	cout << "grazing rate" << '\n';
        cout << g << '\n';
	double d_z = 0.067; //death rate zoop
	cout << "death rate zoop" << '\n';
        cout << d_z << '\n';
        double d_z2 = 1.5;// //quadratic death rate zoop
        cout << "quadratic death rate zoop" << '\n';
        cout << d_z2 << '\n';
	double c_z= 0.3; // conversion rate phyto to zoop
	cout << "conversion rate phyto to zoop rate" << '\n';
        cout << c_z << '\n';
	double kz = 0.226;
	cout << "half saturation constant for grazing" << '\n';
        cout << kz << endl;
	// area in m^2 of a grid square with carrying capacity Kc   
	const double S = 5.8*pow(10.0, 6)*5*pow(10.0, 6)/(lenlo1*lenlt1);
	
	double theta_max=0.04; // maximum chl to c ratio in g.g-1 (Geider 1997)
	double MMC=12.011; // molar mass of carbon

	// reserve memory depending on trajectory reading mode
	int to_reserve = 15000000;
	if (tot_trajs>1){
	  to_reserve=250000*tot_trajs;
	}
	//initiate trait vectors
	vec Nc_vec;
	Nc_vec.reserve(to_reserve);
	vec mu_max_vec;
	mu_max_vec.reserve(to_reserve);
	vec_i sp_id_vec;
	sp_id_vec.reserve(to_reserve);
	vec lt_vec;
	lt_vec.reserve(to_reserve);
	vec lo_vec;
	lo_vec.reserve(to_reserve);
	vec_i p_id_vec;
	p_id_vec.reserve(to_reserve);
	vec t_vec;
	t_vec.reserve(to_reserve);
	vec B_vec;
	B_vec.reserve(to_reserve);
	vec To_vec;	
	To_vec.reserve(to_reserve);
	vec Zo_vec;
	Zo_vec.reserve(to_reserve);
	vec chl_vec;
	chl_vec.reserve(to_reserve);
	vec_i ke_vec;
	ke_vec.reserve(to_reserve);
	cout << B_init<< '\n';
	cout << n_species_tot<< endl;
	int counter = 0;
        const int n_traj = lon_traj0.size();
	for (int i=0; i<n_species_tot; ++i) {
		int count = round(B_init*S/m0*lenlo1*lenlt1);
		for (int j=0; j<count; ++j) {
                        int id_traj = rand() % n_traj;
			To_vec.push_back(T_opts[i]);
			Nc_vec.push_back(Nc_all[i]);
			mu_max_vec.push_back(mumax_all[i]);
			sp_id_vec.push_back(i);
			lt_vec.push_back(lat_traj0[id_traj]);
			lo_vec.push_back(lon_traj0[id_traj]);
			ke_vec.push_back(ke_traj0[id_traj]);
			p_id_vec.push_back(id_traj);
			t_vec.push_back(1);
			B_vec.push_back(m0/S);
			Zo_vec.push_back(c_z*m0/S);
			chl_vec.push_back((m0/S)*(106/16)*MMC*theta_max); // initiate chl with maximum c:chl ratio
			counter++;
		}
	}
	const int n_init = B_vec.size();
	vec_i free_keys;
	for (int i=0; i<n_traj-n_init; ++i) {
		free_keys.push_back(n_init+i);
	}
	cout << free_keys.size() << endl;

	// initiate follow trajectories
	robin_hood::unordered_map<int, vec> follow_part_lat;
	robin_hood::unordered_map<int, vec> follow_part_lon;
	robin_hood::unordered_map<int, vec> follow_part_sp;
	robin_hood::unordered_map<int, vec> follow_part_pid;
	int n_to_follow=1000;
	vec alives;
	alives.reserve(n_to_follow);
	vec alives_pid;
	alives_pid.reserve(n_to_follow);
	cout << "Initial number of particles:" << endl;
	cout << n_init << '\n';
	uniform_int_distribution<int> distribution_int(0,n_init-1);
	for (int i=0; i<n_to_follow; ++i) {
		int j= distribution_int(generator);
		alives.push_back(i);
		alives_pid.push_back(p_id_vec[j]);
		follow_part_lat[i].push_back(lt_vec[j]);
		follow_part_lon[i].push_back(lo_vec[j]);
		follow_part_sp[i].push_back(sp_id_vec[j]);
		follow_part_pid[i].push_back(p_id_vec[j]);
	}

	cout << "Number of time step of the simulation:"<< '\n';
	cout << n_steps << endl;

	// initiate follow species dictionaries (unordered maps)
	robin_hood::unordered_map<int, vec> follow_B_species=initiate_follow_B_species(n_species_tot, n_steps);
	robin_hood::unordered_map<int, vec> follow_B_species_s=initiate_follow_B_species(n_species_tot, n_steps);
	robin_hood::unordered_map<int, vec> follow_B_species_n=initiate_follow_B_species(n_species_tot, n_steps);
	robin_hood::unordered_map<int, robin_hood::unordered_map<int, vec>> follow_B_species_transects;
	robin_hood::unordered_map<int, robin_hood::unordered_map<int, vec>> follow_Z_transects;
	vec_i ind_lt = {16, 52, 89, 125, 16, 52, 89, 125, 16, 52, 89, 125};
	vec_i ind_lo = {18, 18, 18, 18, 60, 60, 60, 60, 102, 102, 102, 102};
	vec_i indexes_transects; 
	for (int i=0; i<12; ++i) {
		for (int j=0 ; j<4; ++j){
			int ilat = ind_lt[i]+j;
			for (int k=0 ; k<4; ++k){
				int ilon = ind_lo[i]+k;
				indexes_transects.push_back(ilon*lenlt1+ilat);
			}
		}
	}
	cout << indexes_transects.size() << endl;
	robin_hood::unordered_map <int, int> transects_mapping;
	for (int i=0; i<12*16; ++i) {
		int u = floor(i/16);
		transects_mapping[indexes_transects[i]] = u;
		if ( (i%16) == 0){
			follow_B_species_transects[u] = initiate_follow_B_species(n_species_tot, n_steps);
			follow_Z_transects[u] = initiate_follow_B_species(1, n_steps);
		}
	}
	robin_hood::unordered_set<int> indexes_transects_set(indexes_transects.begin(), indexes_transects.end());
	
	cout << "ok" << endl;
	vec follow_B(n_steps, 0);
	vec follow_Z(n_steps, 0);
	vec follow_Z_n(n_steps, 0);
	vec follow_Z_s(n_steps, 0);
	
	double mean_ti = 0.0;
	const int coff = 2;
	const double thresh_dup=coff*m0/S;
        cout << "Duplication threshold:" << '\n';
        cout << thresh_dup << '\n';
	const double thresh_death=1.5*pow(10.0,-5);
	double Kc = 1.0;
	cout << "Carryng capacity of a grid cell:" << '\n';
	cout << Kc << '\n';
	
	// Vectors to store flux at the encounter of the two gyre 
	vec flows1;
	vec flows2;
	vec flows3;
	vec flows4;
	vec flows1_p;
        vec flows2_p;
        vec flows3_p;
        vec flows4_p;
	int n_years_loop = stoi(nytraj);
	int t_loop = 365*n_years_loop/dt_bio;
	cout << "time step of trajectories looping:" <<'\n';
	cout << t_loop << endl;
	
	std::ostringstream buffer;
	lat_traj0.clear();            // clears elements
	lat_traj0.shrink_to_fit();    // optional, request to free capacity
	lon_traj0.clear();
	lon_traj0.shrink_to_fit();
	ke_traj0.clear();
	ke_traj0.shrink_to_fit();

	vec_i n_part_vector;
	n_part_vector.reserve(n_steps);

	int block_time=1;
	auto start = std::chrono::high_resolution_clock::now();	
	// main loop
	for (int t=0; t<n_steps; ++t) {
		if (t%block_time==0){
			start = std::chrono::high_resolution_clock::now();
		}

		string t_str = to_string(t);
		// time step indice in the year
		double idt = (t/step_phy)%(365*n_years/dt_phy);

		int ind_t = (int)idt%(365*n_years_loop/dt_phy);
		string i_t = to_string(ind_t);

		int i_ti = stoi(i_t);
                int i_ti0 = i_ti%365;
                string it = to_string(i_ti0);

		
		// Load environmental variables of the time step
		vec Nut_vec1 = choose_nut(season, nut_field, it);
		vec Temp_vec1 = choose_temp(T_field, it);
		vec Rad_vec1 = choose_rad(it);
		vec SSD_vec1 = choose_ssd(it);
		vec MLD_vec1 = choose_mld(it);
	
		// Load particle positions of the time step (only at physical time step and particle trajectories rebootals 
		vec_f lat_traj;
		vec_f lon_traj;
		vec_i ke_traj;
		// load trajectories if update physical time step is reached
		if (( t%step_phy==0 & t!=0) && Trsprt==1){ 

		  if (tot_trajs==1){
			  // read single large file for high number of particles simulations
		    read_trajectory_file(field, N_traj, i_t, lat_traj, lon_traj, ke_traj);
		  } else{
			  // read several small nc file for low number of particles simulations
                    int to_reserve0=2000000*(tot_trajs);
                    lat_traj.reserve(to_reserve0);
                    lon_traj.reserve(to_reserve0);
                    ke_traj.reserve(to_reserve0);
                    for (int i=0; i<tot_trajs; ++i){
                      string setx=to_string(i);
                      vec lat_traj1 = read_nc_day("lat", field , N_traj, i_t, "set"+setx, nytraj);
                      vec lon_traj1 = read_nc_day("lon", field , N_traj, i_t, "set"+setx, nytraj);
                      vec_i ke_traj1 = read_nc_day_i("key", field , N_traj, i_t, "set"+setx, nytraj);

                      lat_traj.insert( lat_traj.end(), lat_traj1.begin(), lat_traj1.end() );
                      lon_traj.insert( lon_traj.end(), lon_traj1.begin(), lon_traj1.end() );
                      ke_traj.insert( ke_traj.end(), ke_traj1.begin(), ke_traj1.end() );
                    }
		  }
		}
		             

		int n_B = B_vec.size();
		n_part_vector.push_back(n_B);

		// Global statistics of environment
                buffer << "Number of particles:" << '\n';
                buffer << n_B << '\n';


		// Construct "predator" vector (considered as the load of a grid point of size step1)
		auto P_mat_vec_output = construct_P_mat_vec(lenlt1, lenlo1,ke_vec, B_vec,Zo_vec,chl_vec, step1);
		//cout << "preds constructed" << '\n';
		auto P_mat_vec = move(P_mat_vec_output.P_mat_v); 
		auto Z_mat_vec = move(P_mat_vec_output.Z_mat_v);
		auto NP_mat_vec = move(P_mat_vec_output.NP_mat_v);
		auto CHL_mat_vec= move(P_mat_vec_output.chl_mat_v);

		// Construct environmental vectors (environmental parameters of each particles)
		// & Follow total biomass and individual species biomass
		robin_hood::unordered_map<int, vec> species_map=initiate_species_map(lenlt1*lenlo1, n_species_tot);
		const clock_t bt1 = clock();
		auto env_vecs = construct_env_vecs(t, n_species_tot,lenlt1,lenlo1,ke_vec,sp_id_vec,lt_vec,lo_vec,B_vec,chl_vec, step, step0,step1,P_mat_vec,Z_mat_vec,CHL_mat_vec, NP_mat_vec,Nut_vec1,Temp_vec1,Rad_vec1, SSD_vec1, MLD_vec1, species_map,follow_B_species,follow_B_species_s ,follow_B_species_n,follow_B_species_transects,indexes_transects_set,transects_mapping,follow_B, Zo_vec, follow_Z, follow_Z_n, follow_Z_s, follow_Z_transects);
		auto P_vec = move(env_vecs.P_vec); //competition vector (tot B)
		auto N_vec = move(env_vecs.N_vec); // Nutrient vector
		auto NK_vec = move(env_vecs.NK_vec); // Carrying capacity vector
		auto T_vec = move(env_vecs.T_vec); //Temperature vector
		auto R_vec = move(env_vecs.R_vec); //Radiation vector
		auto S_vec = move(env_vecs.S_vec); // SSD vector
		auto M_vec = move(env_vecs.M_vec); // MLD vector
		auto sum_NK = move(env_vecs.sum_NK); //sum of NK
		auto sum_N = move(env_vecs.sum_N); //sum of N
		auto Z_vec = move(env_vecs.Z_vec); //predator vector
		auto chl_t_vec = move(env_vecs.chl_t_vec); // tot chl_vec (in competitive grid points)
		//auto NP_vec = move(env_vecs.NP_vec); // number of particle vector

		vec repro_mu;
		vec_i repro_sp_id;
		vec repro_Nc;
		vec repro_B;
		vec repro_chl;
		vec repro_Z;
		vec repro_To;
		vec_i deaths;
		vec lt_rep;
		vec lo_rep;
		vec_i p_id_rep;
		vec_i ke_rep;
		robin_hood::unordered_map<int, double> Ztr_dict;
		// growth (parallel or not depending on the mode
		if (tot_trajs!=1){	

    		  auto growth_vecs = growth(t,lenlo1, lenlt1,step_phy,ke_unique,n_species_tot1, n_B,L_lim,SS_lim,tauT,AT,TN,BT,bT,d,g,c_z,d_z,d_z2,kz,Kc,e_w,e_p,theta_max,dt_bio,thresh_dup,thresh_death,T_vec,To_vec,NK_vec,S_vec,M_vec,R_vec,sp_id_vec,mu_max_vec,alpha_all,P_vec,Z_vec,Zo_vec, chl_t_vec,Nc_vec,N_vec,B_vec, chl_vec,lt_vec,lo_vec,p_id_vec, ke_vec,NP_mat_vec ,Trsprt, CC, step0, GT, volume_reference, Qns_all);
                
       		  repro_mu=growth_vecs.repro_mu;
                  repro_sp_id=growth_vecs.repro_sp_id;
                  repro_Nc=growth_vecs.repro_Nc;
                  repro_B=growth_vecs.repro_B;
                  repro_chl=growth_vecs.repro_chl;
                  repro_Z=growth_vecs.repro_Z;
                  repro_To=growth_vecs.repro_To;
                  deaths=growth_vecs.deaths;
                  lt_rep=growth_vecs.lt_rep;
                  lo_rep=growth_vecs.lo_rep;;
                  p_id_rep=growth_vecs.p_id_rep;
                  ke_rep=growth_vecs.ke_rep;
                  Ztr_dict=growth_vecs.Ztr_dict;
		} else{		
			// parallel multicore growth
		  auto growth_output = run_parallel_growth(t,B_vec, chl_vec, Zo_vec, NP_mat_vec,chl_t_vec, T_vec, To_vec, NK_vec, S_vec, M_vec, R_vec,sp_id_vec, mu_max_vec, alpha_all, P_vec, Z_vec, Nc_vec, N_vec, lt_vec, lo_vec, p_id_vec,ke_vec,lenlt1, lenlo1, step_phy, ke_unique, n_species_tot1, n_B,L_lim, SS_lim, tauT, AT, TN, BT, bT,d, g, c_z, d_z, d_z2, kz, Kc,e_w, e_p, theta_max, dt_bio,thresh_dup, thresh_death, Trsprt, CC, step0, GT, volume_reference, Qns_all);
		// ----------------------- Retrieve results -----------------------
		  repro_mu      = move(growth_output.repro_mu);
		  repro_sp_id = move(growth_output.repro_sp_id);
		  repro_Nc      = move(growth_output.repro_Nc);
		  repro_B       = move(growth_output.repro_B);
		  repro_chl     = move(growth_output.repro_chl);
		  repro_Z       = move(growth_output.repro_Z);
		  repro_To      = move(growth_output.repro_To);
		  deaths      = move(growth_output.deaths);
		  lt_rep        = move(growth_output.lt_rep);
		  lo_rep        = move(growth_output.lo_rep);
		  p_id_rep    = move(growth_output.p_id_rep);
		  ke_rep      = move(growth_output.ke_rep);
		  Ztr_dict = move(growth_output.Ztr_dict);
		
		  sort(deaths.begin(), deaths.end());
		}



		int n_free=free_keys.size();
		int n_tot=0;
		vec_f latits(n_free, 0);
                vec_f longis(n_free, 0);				
		vec_i kes(n_free, 0);
		// Construct vectors of available trajectories positions
		if (t%t_loop != 0 or t==0){ 
		  n_tot =n_free+n_B;
		  if (Trsprt==1 & t%step_phy==0 & t!=0){
		    transform(free_keys.begin(), free_keys.end(), latits.begin(), [lat_traj](size_t id) {return lat_traj[id];});
		    transform(free_keys.begin(), free_keys.end(), longis.begin(), [lon_traj](size_t id) {return lon_traj[id];});
		    transform(free_keys.begin(), free_keys.end(), kes.begin(), [ke_traj](size_t id) {return ke_traj[id];});
		  }
		} else if (t%t_loop==0 && t!=0){ //&& t != 0
		  latits.clear();
		  longis.clear();
		  kes.clear();
                  latits=lat_traj;
		  longis=lon_traj;
		  kes=ke_traj;
		  free_keys.clear();
		  for (int k=0; k<latits.size(); ++k){
		    free_keys.push_back(k);
		  }
		  n_free = free_keys.size();
		}
		// Partition available position in a grid of step 'step0'
		robin_hood::unordered_map<int, vec_f> lat_dict;
                robin_hood::unordered_map<int, vec_f> lon_dict; 
                robin_hood::unordered_map<int, vec_i> pid_dict;
		if ((Trsprt == 1 && t % step_phy == 0 && t!=0) || (t % t_loop == 0 && Trsprt == 1 && t!=0)){ 
		  auto start1 = std::chrono::high_resolution_clock::now();
		  result mapping;
		  if (tot_trajs!=1){
		    mapping=pos_mapping_bis(latits, longis, free_keys, kes);
		  } else{
		    mapping=pos_mapping_parallel(latits, longis, free_keys, kes);
		  }

		  buffer <<  "Time for position partitioning" << '\n';		
		  auto end1 = std::chrono::high_resolution_clock::now();
                  std::chrono::duration<double> elapsed1 = end1 - start1;
                  buffer << elapsed1.count() << '\n';

		  lat_dict = mapping.lt_dict;
		  lon_dict = mapping.lo_dict;
		  pid_dict = mapping.p_id_dict;
		}
			
		//rebooting trajectories every year
		if (t%t_loop==0  && Trsprt==1 && t !=0){ // && t !=0
                  buffer << "rebooting" << '\n';
		  auto failed_reboot=reboot_trajectories_parallel(t,lenlo1, lenlt1,free_keys,ke_vec,p_id_vec,lt_vec, lo_vec, lat_dict, lon_dict, pid_dict, step0);
		  reboot_fail_update(failed_reboot,mu_max_vec,B_vec,chl_vec ,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec,P_vec, N_vec,NK_vec,T_vec ,R_vec, S_vec, M_vec, ke_vec,Zo_vec, GT);
		  n_free = free_keys.size();
		  n_B=p_id_vec.size();
		  
		  buffer << "Total reboot fail: " << '\n';
		  buffer << failed_reboot.size() << '\n';
		  buffer << "rebooting done" << '\n';
                }


		if (Trsprt==1 & t%step_phy==0 & t!=0){ // & t!=0
		  // Reproduction (duplication of particles)
		  auto start2 = std::chrono::high_resolution_clock::now();
		  int N_repro = lt_rep.size();
		  auto repro_vecs=reproduction(N_repro,lat_dict,lon_dict,pid_dict,lt_rep,lo_rep,ke_rep,p_id_rep, free_keys, n_trajs_tot);
		  //cout << "Computational time of reproduction step1:" << '\n';
		  //cout << float( clock () - begin_time0 ) /  CLOCKS_PER_SEC << '\n';
		  vec repro_lt=repro_vecs.repro_lt;
                  vec repro_lo=repro_vecs.repro_lo;
		  vec_i to_remove=repro_vecs.to_remove;
		  vec_i failed_repros=repro_vecs.failed_repros;
		  int count_error=repro_vecs.count_error;
		  //int count_error0=repro_vecs.count_error0;
		  //double mean_d=repro_vecs.mean_d;
		  vec_i repro_p_id_parents=repro_vecs.repro_p_id_parents;
		  vec_i repro_p_id_child=repro_vecs.repro_p_id_child;
		  vec_i p_id_vec_copy = p_id_vec;
		  // Reproduction step 2: update vectors (deaths and duplication of particles)
		  int n_update=reproduction_update(failed_repros,free_keys,mu_max_vec,B_vec, chl_vec,Zo_vec,ke_vec,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec,deaths,repro_mu,repro_Nc,repro_B, repro_chl,repro_Z,repro_p_id_child,repro_sp_id,repro_lt,repro_lo,repro_To,ke_rep,to_remove, GT);
		  auto end2 = std::chrono::high_resolution_clock::now();
                  std::chrono::duration<double> elapsed2 = end2 - start2;
                  buffer << "time for reprod" << '\n';
                  buffer << elapsed2.count() << '\n';	
		  buffer << "N repro:"  << '\n';
		  buffer << repro_B.size() << '\n';
		  buffer << "N deaths:"  << '\n';
                  buffer << deaths.size() << '\n';
		  //cout << "ok7" << endl;
		  double perc_f = count_error*100.0/(double)N_repro;
		  // Reproduction checks
		  //cout << "Failed reproductions:" << '\n';
		  //cout << count_error0 <<'\n';
		  //cout << "Error finding trajectories:" << '\n';
		  //cout << count_error << '\n';
		  //if (count_error>0){
		  //	buffer << "Mean distance to duplication:" << '\n';
		  //	buffer << mean_d <<'\n';
		  //}
		  //cout << "Number of particles supposed to divide:" << '\n';
		  //cout << N_repro << '\n';
		  //cout << "Number of particles actually dividing:" << '\n';
                  //cout << repro_lt.size() << '\n';
		  if (perc_f>0){
		  	buffer << "Percentage reproduction failure:" << '\n';
		  	buffer << perc_f << '\n'; 
		  }
		  //cout << "Computational time of reproduction:" << '\n';
		  //cout << float( clock () - begin_time0 ) /  CLOCKS_PER_SEC << '\n';
		  //cout << "Number of particle dying:" << '\n';
		  //cout << deaths.size() << '\n';
		  
		  // redistribute zooplankton biomass of dead cells		
		  redistribute_zoo(Zo_vec, Ztr_dict, ke_vec, NP_mat_vec);
 
		  // Update position (at the physical time step) and calculating fluxes between northern and southern gyre
		  updating_positions(n_update,p_id_vec,lt_vec,lo_vec,B_vec,ke_vec,lat_traj,lon_traj,ke_traj,flows1,flows2,flows3,flows4,flows1_p,flows2_p,flows3_p,flows4_p);  
		  // Update maps to follow particles
		  if (t<t_loop & t!=0){
		    follow_particles_update(alives_pid,alives,follow_part_lat,follow_part_lon,follow_part_sp,follow_part_pid,deaths,repro_p_id_parents,repro_p_id_child,repro_lt,repro_lo,repro_sp_id,lt_rep,lt_vec,lo_vec,sp_id_vec,p_id_vec,p_id_vec_copy,t, n_trajs_tot);		
		  }
		} else {
		  // only remove dead particles when there is no transport (no duplication of particles) or in a biological time step
		  vec_i p_id_vec_copy= p_id_vec;
		  deaths_update(deaths,free_keys,mu_max_vec,B_vec,chl_vec,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec, Zo_vec,ke_vec, GT);
		  //cout << "time deaths:" << '\n';
                  //cout << float( clock () - bt3 ) /  CLOCKS_PER_SEC << '\n';		  
		  // redistribute zooplankton biomass of dead cells
		  //const clock_t bt4 = clock();
		  //cout << "okoo4" << endl;
		  if (GT=="2" | GT=="3" | GT=="4" | GT=="5"){
		  	redistribute_zoo(Zo_vec, Ztr_dict, ke_vec, NP_mat_vec);
		  }
		  if (Trsprt==1 & t<t_loop){
		    vec repro_lt={-1};
                    vec repro_lo={-1};
                    vec to_remove={-1};
                    vec_i failed_repros={-1};
                    vec_i repro_p_id_parents={-1};
                    vec_i repro_p_id_child={-1};
                    follow_particles_update(alives_pid,alives,follow_part_lat,follow_part_lon,follow_part_sp,follow_part_pid,deaths,repro_p_id_parents,repro_p_id_child,repro_lt,repro_lo,repro_sp_id,lt_rep,lt_vec,lo_vec,sp_id_vec,p_id_vec,p_id_vec_copy,t, n_trajs_tot); 
		  }
                }
		//saving species matrix (for the last year of simulation)
		if (t%step_save==1 & t>=start_save){
			int ntot_to_save=n_species_tot+1; //+1 for zooplankton
			ofstream file;
			file.open("species_matrices/spec_mat_"+t_str+"_"+suffix+".txt");
			for (int i=0; i<lenlo1*lenlt1; ++i){
				for (int j=0; j<n_species_tot; ++j){
        				file << species_map[j][i];
        				file << " ";
				}
				file << "\n";
  			}	
  			file.close();

			// savind phytop matrix
			ofstream file_c;
			file_c.open("chl_matrices/chl_mat_"+t_str+"_"+suffix+".txt");
			for (int i=0; i<lenlo1*lenlt1; ++i){
				file_c << CHL_mat_vec[i];
				file_c << " ";
			}
			file_c.close();
			// saving zoop matrix
			if (GT=="2" | GT=="3" | GT=="4" | GT=="5"){
				//cout << "saving zoop file" << '\n';
				//cout << GT << '\n';			
				//int ind_zoop=ntot_to_save-1;
				ofstream file_z;
				file_z.open("zoop_matrices/zoop_mat_"+t_str+"_"+suffix+".txt");
				for (int i=0; i<lenlo1*lenlt1; ++i){
			//	for (int i=0; i<(lenlo/2)*(lenlt/2); ++i){
					//cout << species_map1[ind_zoop][i] << '\n';
					file_z << Z_mat_vec[i];
					file_z << " ";
				}
				file_z.close();
			}
		}
		//cout << follow_B_species.size() << '\n';
		//cout << follow_B_species_n.size() << '\n';
		//cout << follow_B_species_s.size() << '\n';
		buffer << "time step:"<< '\n';
		buffer << t << '\n';
		//cout << "Computational time of the time step:"<< '\n';
		//cout << float( clock () - begin_time ) / CLOCKS_PER_SEC << '\n';
		//cout << " " << '\n';
		//cout << t << endl;
		if (t % block_time == 0  && t!=0) { // && t!=0
			auto end = std::chrono::high_resolution_clock::now();
			std::chrono::duration<double> elapsed = end - start;
			buffer << "Time of " << block_time << " steps" << '\n';
			
			buffer << elapsed.count() << '\n';
			//buffer << '\n' << '\n';
                        cout << buffer.str() << flush;
                        buffer.str("");  // clear content
                        buffer.clear();  // reset error flags
                }

			
		//buffer << "time step:"<< '\n';
		//buffer << t << '\n';
		//buffer << "Computational time of the time step:"<< '\n';
		//auto end = std::chrono::high_resolution_clock::now();
		//std::chrono::duration<double> elapsed = end - start;
		//buffer << elapsed.count() << '\n';
		//buffer << '\n' << '\n';
		//buffer << "time step:"<< '\n';
		//buffer
	//	cout << t << '\n';

	}
	// save follow files
	ofstream file0;
	file0.open("follow_B_"+suffix+".txt");
	for (int i=0; i<follow_B.size(); ++i){
		file0 << follow_B[i];
		file0 << " ";
	}
	file0.close();
	
	if (GT=="2" | GT=="3" | GT=="4" | GT=="5"){	
		ofstream file1;
		file1.open("follow_Z_"+suffix+".txt");
		for (int i=0; i<follow_Z.size(); ++i){
			file1 << follow_Z[i];
			file1 << " ";
		}
		file1.close();

		ofstream file2;
        	file2.open("follow_Z_n_"+suffix+".txt");
        	for (int i=0; i<follow_Z_n.size(); ++i){
                	file2 << follow_Z_n[i];
                	file2 << " ";
        	}
        	file2.close();

		ofstream file3;
        	file3.open("follow_Z_s_"+suffix+".txt");
        	for (int i=0; i<follow_Z_s.size(); ++i){
                	file3 << follow_Z_s[i];
                	file3 << " ";
        	}
        	file3.close();
	}

	ofstream file4;
        file4.open("number_of_particles_"+suffix+".txt");
        for (int i=0; i<n_part_vector.size(); ++i){
                file4 << n_part_vector[i];
                file4 << " ";
        }
        file4.close();
	
	write_follow_B_species("follow_B/follow_B_species",suffix,follow_B_species,n_species_tot,n_steps);
	write_follow_B_species("follow_B/follow_B_species_n",suffix,follow_B_species_n,n_species_tot,n_steps);
	write_follow_B_species("follow_B/follow_B_species_s",suffix,follow_B_species_s,n_species_tot,n_steps);
	for (int i=0; i<12; ++i){
	  string is=to_string(i);
	  write_follow_B_species("follow_B/follow_B_species_"+is,suffix,follow_B_species_transects[i],n_species_tot,n_steps);
	  write_follow_B_species("follow_Z/follow_Z_"+is,suffix,follow_Z_transects[i],1,n_steps);
	}

	//writing follow files (trajectories)
	write_follow_file("follow_part_lat", suffix,follow_part_lat);
	write_follow_file("follow_part_lon", suffix,follow_part_lon);
	write_follow_file("follow_part_sp", suffix,follow_part_sp);
        write_follow_file("follow_part_pid", suffix,follow_part_pid);

	//writing flow and flow_p files
	write_flow_file("flows1", suffix,flows1);
	write_flow_file("flows2", suffix,flows2);
	write_flow_file("flows3", suffix,flows3);
	write_flow_file("flows4", suffix,flows4);
	write_flow_file("flows1_p", suffix,flows1_p);
        write_flow_file("flows2_p", suffix,flows2_p);
        write_flow_file("flows3_p", suffix,flows3_p);
        write_flow_file("flows4_p", suffix,flows4_p);

	return 0;
}
