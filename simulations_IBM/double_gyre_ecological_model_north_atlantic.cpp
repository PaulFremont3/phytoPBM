// Written by Paul Fremont, not to distribute, share, publish (including modified versions), or use for publication
#include <fstream>
#include <vector>
#include <cstdlib>
#include <iostream>
#include <map>
//#include <unordered_map>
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
#include <unordered_set>
//#include <netcdf.h>
//#include "hdf5.h"
//#include <netcdf_par.h>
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
	//H5Eset_auto(H5E_DEFAULT, NULL, NULL);
	//H5Eset_auto2(H5E_DEFAULT, NULL, NULL);
	//nc_set_log_level(0);
	//for (int i=0;i<16; ++i ){
	//	cout << argv[i] << '\n';
	//}
	//cout << vector::max_size() <<'\n';
	//cout << "ok" << endl;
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

	string DZ2 = argv[16];
        double dz2=stod(DZ2); // quad mort Z

	string vref=argv[17]; // volume of reference in L
	double volume_reference=stod(vref);
	volume_reference=volume_reference/1000; // volume of reference=1000L (1 m^3) for volume_reference=1
	cout << "volume reference (m^3)" <<endl;
	cout << volume_reference << endl;
	//cout << GR << '\n';	
	//cout << grate << '\n';
	cout << grate << endl;

        string nytraj = argv[18]; // number of years trajectories
	cout << nytraj << endl;

	string tot_trajo= argv[19];
	const int tot_trajs = stoi(tot_trajo);
	//vec lat_traj = choose_pos("lat", field, N_traj, it_0, "set0");
        //vec lon_traj = choose_pos("lon", field, N_traj, it_0, "set0");
	//vec lat_traj1 = choose_pos("lat", field , N_traj, it_0, "set1");
        //vec lon_traj1 = choose_pos("lon", field , N_traj, it_0, "set1");
	//vec lat_traj2 = choose_pos("lat", field , N_traj, it_0, "set2");
        //vec lon_traj2 = choose_pos("lon", field , N_traj, it_0, "set2");
	//int tot_trajs = 70;
	vec_f lat_traj0;
        vec_f lon_traj0;
        vec_i ke_traj0;
	//size_t block_size = 2000000;
	if (tot_trajs==1){ 
	  read_trajectory_file(field, N_traj, it_0, lat_traj0, lon_traj0, ke_traj0);
	} else{
	  for (int i=0; i<tot_trajs; ++i){
              string setx=to_string(i);
                //cout << setx << endl;
                vec lat_traj1 = read_nc_day("lat", field , N_traj, it_0, "set"+setx, nytraj);
                vec lon_traj1 = read_nc_day("lon", field , N_traj, it_0, "set"+setx, nytraj);
                vec_i ke_traj1 = read_nc_day_i("key", field , N_traj, it_0, "set"+setx, nytraj);
                //cout <<lon_traj1.size()<< endl;
                lat_traj0.insert( lat_traj0.end(), lat_traj1.begin(), lat_traj1.end() );
                lon_traj0.insert( lon_traj0.end(), lon_traj1.begin(), lon_traj1.end() );
                ke_traj0.insert( ke_traj0.end(), ke_traj1.begin(), ke_traj1.end() );
          }
	}
	
	  //lat_traj0.resize(block_size * tot_trajs);
        //lon_traj0.resize(block_size * tot_trajs);
        //ke_traj0.resize(block_size * tot_trajs);
        //load_trajectories_parallel(tot_trajs,block_size,field,N_traj,it_0,nytraj,lat_traj0,lon_traj0,ke_traj0);
        
	
	//int tot_trajs = 70;
	//size_t block_size = 2000000;
	//MPI_Init(&argc, &argv);

        //std::vector<float> lat_traj0, lon_traj0;
        //std::vector<int> ke_traj0;

        //load_trajectories_parallel_mpi(tot_trajs, block_size, field, N_traj, it_0, nytraj,lat_traj0, lon_traj0, ke_traj0, MPI_COMM_WORLD);

        //MPI_Finalize();

	//vec lat_traj0 = read_nc_day("lat", field, N_traj, it_0, "set0", nytraj);
        //vec lon_traj0 = read_nc_day("lon", field, N_traj, it_0, "set0", nytraj);
	//vec_i ke_traj0 = read_nc_day_i("key", field, N_traj, it_0, "set0", nytraj);
	//int tot_trajs = 70;
	//for (int i=1; i<tot_trajs; ++i){
	//	string setx=to_string(i);
		//cout << setx << endl;
        	//vec lat_traj1 = read_nc_day("lat", field , N_traj, it_0, "set"+setx, nytraj);
        	//vec lon_traj1 = read_nc_day("lon", field , N_traj, it_0, "set"+setx, nytraj);
                //vec_i ke_traj1 = read_nc_day_i("key", field , N_traj, it_0, "set"+setx, nytraj);
		//cout <<lon_traj1.size()<< endl;
        	//lat_traj0.insert( lat_traj0.end(), lat_traj1.begin(), lat_traj1.end() );
        	//lon_traj0.insert( lon_traj0.end(), lon_traj1.begin(), lon_traj1.end() );
		//ke_traj0.insert( ke_traj0.end(), ke_traj1.begin(), ke_traj1.end() );
	//}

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
	//growth rates parameters for the different phytoplankton groups # ward 
	//const double a_diatom = 3.8;
	//const double a_euk = 2.1;
	//const double a_syne = 1.4;
	//const double a_pico = 1.0;
	//const double b = -0.15;
	//
	//dutkiewicz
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

	string init;
	init+= argv[20];
	double binit=stod(init);
	cout << binit << endl;

	string start_offset;
	start_offset+=argv[21];
	const int days_offset=stoi(start_offset);

	string follow_parts;
	follow_parts+=argv[22];

	string suffix = se+"_"+season+"_"+field+"_"+nut_field+"_"+T_field+"_"+light+"_"+self_shade+"_"+transport+'_'+n_sp+'_'+m0_si+'_'+ny+'_'+CCap+'_'+GT+'_'+GR+"_dz2-"+DZ2+"_vref"+vref+"_"+nytraj;
        if (init!="0.1"){
		suffix+="_init-"+init;
		cout << suffix << endl;
	}
	if (start_offset!="0"){
		suffix+="_offset-"+start_offset;
		cout << suffix << endl;
	}
	int seed_r = stoi(se);
        generator.seed(seed_r);	
	//uniform_real_distribution<double> distribution(0.0,1.0);
	uniform_real_distribution<double> distribution_d(2.0,6.0);
	uniform_real_distribution<double> distribution_e(0.6,5.0);
	uniform_real_distribution<double> distribution_s(-0.2,2.0);
	uniform_real_distribution<double> distribution_p(-1.0,1.0);	
	for (int i=0; i<n_species; ++i) {
		//double d = distribution(generator)*(6.0-2.0)+2.0;
		//double e = distribution(generator)*(5-0.6)+0.6;
		//double sy = distribution(generator)*(2.0+0.2)-0.2;
		//double p = distribution(generator)*(1.0+1.0)-1.0;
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
	
	//display_vector(mumax_all);
	
	
	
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
	//vector <double> ten_temp_opts=linspace(1,25,10); 
	vec ten_temp_opts;
	double TO=271.15;
	int n_norm=10;
	for (int k=0; k<n_norm; ++k){
		cout << TO << endl;
		ten_temp_opts.push_back(TO);
		TO+=4;
	}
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

	//const int lenlo=126;//for the species_map grid which is 73*63=(146/2)*(126/2)
	//const int lenlt=146;
	//double step = 5*pow(10.0, 6)/(lenlo);

	const int lenlo1=125;
        const int lenlt1=145;
        double step1 = 5*pow(10.0, 6)/(lenlo1);
	double step= step1;
		
	vec_i ke_unique;
	int co=0;
	for (int i=0; i <lenlt1; ++i){
		for (int j=0; j <lenlo1; ++j){
			//string lai0 = to_string(i);
			//string loi0 = to_string(j);
			//string index_name=lai0+'_'+loi0;
			ke_unique.push_back(co);
			co++;
		}
	}
	cout<< "ok0" <<endl;
	//double volume_reference=0.001; // volume of a reference=1000L (1 m^3) for volume_reference=1
	//string ny;
        //ny += argv[3];
        const int n_years = stoi(ny);
        const double dt_bio = 0.04166666666666666; //1 hour
        const int dt_phy = 1;
	const int dt_save = 4;
        const double step_ph = 24;
        const int step_phy = (int)step_ph;
	const double step_sa = 96;
        const int step_save = (int)step_sa;
        const double n_step = 365*24*n_years-2.0;
        int n_steps = (int)n_step;
	const double n_step_save = 365/dt_bio*(n_years-1);
	int start_save=floor(n_step_save);

	const double n_step_save0 = 365/dt_bio*(n_years-2);
        int start_save0=floor(n_step_save0);
        //int start_save=24;
	cout << "Number of steps:" << endl;
	cout << n_steps << '\n';
	cout << "Number of step at which species_matrices are starting to be saved:" << endl;
	cout << start_save << '\n';
	cout << "Number of step at which trajectories are starting to be saved:" << endl;
        cout << start_save0 << '\n';
        //~ cout << n_steps << '\n';
        cout << "Physical time step:" << '\n';
        cout << dt_phy << '\n';
	cout << "Save matrix time step" << '\n';
	cout << dt_save << '\n';
	cout << "Biological time step:" << '\n';
        cout << dt_bio << '\n';
	
	const double B_init = binit/n_species_tot;
	cout << "B_init" << endl;
	cout << B_init << endl;
	double d = 0.1;
	cout << "death rate" << '\n';
	cout << d << '\n';
	double g = grate; //grazing rate
	cout << "grazing rate" << '\n';
        cout << g << '\n';
	double d_z = 0.067; //death rate zoop
	cout << "death rate zoop" << '\n';
        cout << d_z << '\n';
        double d_z2 = dz2;// //quadratic death rate zoop
        cout << "quadratic death rate zoop" << '\n';
        cout << d_z2 << '\n';
	double c_z= 0.3; // conversion rate phyto to zoop
	cout << "conversion rate phyto to zoop rate" << '\n';
        cout << c_z << '\n';
	double kz = 0.226;
	cout << "half saturation constant for grazing" << '\n';
        cout << kz << endl;
	//int tau =i 1;
	// area in m^2 of a grid square with carrying capacity Kc   
	const double S = 5.8*pow(10.0, 6)*5*pow(10.0, 6)/(lenlo1*lenlt1);
	
	double theta_max=0.08; // maximum chl to c ratio upper limit in g.g-1 (Geider 1997)
	double MMC=12.011; // molar mass of carbon

	int to_reserve = 16000000;
	if (tot_trajs>1){
	  to_reserve=250000*tot_trajs;
	}
	//int to_reserve = 15000000;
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
	std::vector<char> trajectory_used(n_traj, false);
	std::mt19937 rng(seed_r); // define seed, e.g. std::random_device{}()
	std::uniform_int_distribution<int> traj_dist(0, n_traj - 1);
	for (int i=0; i<n_species_tot; ++i) {
		int count = round(B_init*S/m0*lenlo1*lenlt1);
		//cout << count << '\n';
		for (int j=0; j<count; ++j) {
                        
			//int id_traj = rand() % n_traj;
			int id_traj;
        		do {
            			id_traj = traj_dist(rng);
        		} while (trajectory_used[id_traj]);
			trajectory_used[id_traj] = true;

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
	//display_vector_i(p_id_vec);
	//const int n_traj = lon_traj.size();
	
	const int n_init = B_vec.size();
	//vec_i free_keys;
	//for (int i=0; i<n_traj-n_init; ++i) {
	//	free_keys.push_back(n_init+i);
	//}
	std::vector<char> occupied(n_traj, false);

	for (int pid : p_id_vec) {
    		if (pid < 0 || pid >= n_traj) {
        		throw std::runtime_error("Invalid trajectory ID in p_id_vec");
    		}
    		occupied[pid] = true;
	}

	vec_i free_keys;
	free_keys.reserve(n_traj - n_init);

	for (int pid = 0; pid < n_traj; ++pid) {
    		if (!occupied[pid]) {
        		free_keys.push_back(pid);
    		}
	}	
	cout << "free keys size" << endl;
	cout << free_keys.size() << endl;
	//display_vector(free_keys);

	robin_hood::unordered_map<int, vec_f> follow_part_lat;
        robin_hood::unordered_map<int, vec_f> follow_part_lon;
        robin_hood::unordered_map<int, vec_i> follow_part_sp;
        robin_hood::unordered_map<int, vec_i> follow_part_pid;
        robin_hood::unordered_map<int, vec_f> follow_part_N;
        robin_hood::unordered_map<int, vec_f> follow_part_T;
        robin_hood::unordered_map<int, vec_f> follow_part_L;
        robin_hood::unordered_map<int, vec_i> follow_part_ke;
	robin_hood::unordered_map<int, int> follow_part_month;
	robin_hood::unordered_map<int, int> follow_part_current_pid;
	robin_hood::unordered_map<int, vec_f> follow_part_B;
	robin_hood::unordered_set<int> tracked_pids;

	int n_to_follow=2400000;
	if (tot_trajs>1){
		n_to_follow=96000;
	}
	//int n_to_follow=2400;
	//if (vref=="1"){
	//  n_to_follow=1200000;
	//} else {
	//  n_to_follow=2400000;
	//}
        vec_i alives;
        alives.reserve(n_to_follow);
        vec_i alives_pid;
        alives_pid.reserve(n_to_follow);
	unordered_set<int> selected_pid;	

	//~ cout << n_init << '\n';
	//~ display_vector(p_id_vec);
	//robin_hood::unordered_map<int, vec> follow_part_lat;
	//robin_hood::unordered_map<int, vec> follow_part_lon;
	//robin_hood::unordered_map<int, vec> follow_part_sp;
	//robin_hood::unordered_map<int, vec> follow_part_pid;
	//map<int, int> current_pid;
	//int n_to_follow=1000;
	//vec alives;
	//alives.reserve(n_to_follow);
	//vec alives_pid;
	//alives_pid.reserve(n_to_follow);
	cout << "Initial number of particles:" << endl;
	cout << n_init << '\n';
	//uniform_int_distribution<int> distribution_int(0,n_init-1);
	//for (int i=0; i<n_to_follow; ++i) {
	//	int j= distribution_int(generator);
	//	alives.push_back(i);
	//	alives_pid.push_back(p_id_vec[j]);
		//for (int t=0; t<29196; ++t){
	//	follow_part_lat[i].push_back(lt_vec[j]);
	//	follow_part_lon[i].push_back(lo_vec[j]);
	//	follow_part_sp[i].push_back(sp_id_vec[j]);
	//	follow_part_pid[i].push_back(p_id_vec[j]);
		//}
		//current_pid[i] = i;
	//}

	//display_vector(follow_part_pid[0]);
	//~ double Kc;
	cout << "Number of time step of the simulation:"<< '\n';
	cout << n_steps << endl;
	
	//double follow_B_species [n_steps][n_species_tot]={{0}};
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
				//cout << k << '\n';
				//indexes_transects.push_back(ilat*lenlo1+ilon);
				indexes_transects.push_back(ilon*lenlt1+ilat);
			}
		}
	}
	//display_vector(indexes_transects);
	cout << indexes_transects.size() << endl;
	//vec_i indexes_transects = {18*lenlo1+20,18*lenlo1+21,17*lenlo1+20 ,17*lenlo1+21 ,54*lenlo1+20,54*lenlo1+21,53*lenlo1+20,53*lenlo1+21, 91*lenlo1+20,91*lenlo1+21,90*lenlo1+20, 90*lenlo1+21,127*lenlo1+20,127*lenlo1+21,126*lenlo1+20,126*lenlo1+21, 18*lenlo1+62,18*lenlo1+63,17*lenlo1+62,17*lenlo1+63, 54*lenlo1+62,54*lenlo1+63,53*lenlo1+62, 53*lenlo1+63, 91*lenlo1+62,91*lenlo1+63,90*lenlo1+62,90*lenlo1+63 ,127*lenlo1+62,127*lenlo1+63, 126*lenlo1+62,126*lenlo1+63, 18*lenlo1+104,18*lenlo1+105 ,17*lenlo1+104,17*lenlo1+105, 54*lenlo1+104,54*lenlo1+105, 53*lenlo1+104,53*lenlo1+105 ,91*lenlo1+104, 91*lenlo1+105, 90*lenlo1+104,90*lenlo1+105,  127*lenlo1+104, 127*lenlo1+105, 126*lenlo1+104, 126*lenlo1+105 };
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
	//const double thres = pow(10.0,-14);
	const double thresh_dup=coff*m0/S;
        cout << "Duplication threshold:" << '\n';
        cout << thresh_dup << '\n';
	//const double thresh_death=thres*m0/S;
	const double thresh_death=1.5*pow(10.0,-5);
	//cout << "Death threshold:" << '\n';
        //cout << thresh_death << '\n';
	//cout << mean_ti << '\n';
	//cout << coff << '\n';
	//cout << thres << '\n';
	//auto Kcs = max_element(begin(Nut_vec), end(Nut_vec));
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
	
	int offset_steps=days_offset*24;
	int t1=0+offset_steps; // start simulation at a different time of the year with offset_steps>0
	int tf=n_steps;
	for (int t=t1; t<tf; ++t) {
		//const clock_t begin_time = clock();
		//cout << "okoo-5" << endl;
		if (t%block_time==0){
			start = std::chrono::high_resolution_clock::now();
		}
		//cout << "followed alive:" << '\n';
		//cout << alives.size() << endl;
		string t_str = to_string(t);
		double idt = (t/step_phy)%(365*n_years/dt_phy);
		//if ((t%step_phy)==0){
		//	idt=idt-1;
		//}	
		int ind_t = (int)idt%(365*n_years_loop/dt_phy);
		string i_t = to_string(ind_t);
		//if (t==t_loop){
		//  i_t = 7300;
		//}
		//cout << "ok1"<< endl;
		//cout << "day of simulation (trajectories):" << '\n';
		//cout << i_t << '\n';
		int i_ti = stoi(i_t);
                int i_ti0 = i_ti%365;
                string it = to_string(i_ti0);
		//cout << "day of the year:" << '\n';
                //cout << it << '\n';
		
		//cout << "ok1"<< endl;
		//cout << "okoo-4" << endl;
		// Load environmental variables of the time step
		vec Nut_vec1 = choose_nut(season, nut_field, it);
		vec Temp_vec1 = choose_temp(T_field, it);
		vec Rad_vec1 = choose_rad(it);
		vec SSD_vec1 = choose_ssd(it);
		vec MLD_vec1 = choose_mld(it);
		//cout << "env loaded" << '\n';		
		// Load particle positions of the time step (only at physical time step and particle trajectories rebootals 
		vec_f lat_traj;
		vec_f lon_traj;
		vec_i ke_traj;
		//cout << i_t << endl;
		//cout << t%step_phy << endl;
		//cout << Trsprt << endl;
		//cout << t%step_phy  << endl;
		
		if (( t%step_phy==0 && t!=t1) && Trsprt==1){ //( t%step_phy==1 & t!=0) & Trsprt==1
		  //size_t block_size = 2000000;
		  
		  //auto start1 = std::chrono::high_resolution_clock::now();	
		  //lat_traj.resize(block_size * tot_trajs);
		  //lon_traj.resize(block_size * tot_trajs);
		  //ke_traj.resize(block_size * tot_trajs);
		  //load_trajectories_mpi(tot_trajs,block_size,lat_traj, lon_traj, ke_traj, field, N_traj, i_t, nytraj, mpi_rank, mpi_size);
		  //cout << "ok" << endl;
		  //load_trajectories_parallel(tot_trajs,block_size,field,N_traj,i_t,nytraj,lat_traj,lon_traj,ke_traj);
		  //cout << "okoo-3" << endl;
		  if (tot_trajs==1){
		    read_trajectory_file(field, N_traj, i_t, lat_traj, lon_traj, ke_traj);
		  } else{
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

		    //auto end1 = std::chrono::high_resolution_clock::now();
		  //std::chrono::duration<double> elapsed1 = end1 - start1;
		  //buffer << "time to load trajs" << '\n';
		  //buffer << elapsed1.count() << '\n';
		  //cout << "okoo-2" << endl;
		  //cout << "ok1" << endl;
		  //MPI_Init(&argc, &argv);

		  //std::vector<float> lat_traj, lon_traj;
		  //std::vector<int> ke_traj;

		  //load_trajectories_parallel_mpi(tot_trajs, block_size, field, N_traj, i_t, nytraj,
                   //            lat_traj, lon_traj, ke_traj, MPI_COMM_WORLD);

		  //MPI_Finalize();
		  //size_t block_size = 2000000;  // adjust if variable size differs
		  //lat_traj.resize(block_size * tot_trajs);
		  //lon_traj.resize(block_size * tot_trajs);
		  //ke_traj.resize(block_size * tot_trajs);

		  //std::string set_name;
		  //set_name.reserve(16);

		  //for (int i = 0; i < tot_trajs; ++i) {
    		  //  set_name = "set" + std::to_string(i);

    		  //  size_t offset = i * block_size;

    		  //  read_nc_day_into("lat", field, N_traj, i_t, set_name, nytraj,lat_traj.data() + offset, block_size);

    		  //  read_nc_day_into("lon", field, N_traj, i_t, set_name, nytraj,lon_traj.data() + offset, block_size);

    		  //  read_nc_day_i_into("key", field, N_traj, i_t, set_name, nytraj,ke_traj.data() + offset, block_size);
		  //}
			
		  //int to_reserve0=2000000*(tot_trajs);
		  //lat_traj.reserve(to_reserve0);
		  //lon_traj.reserve(to_reserve0);
   		  //ke_traj.reserve(to_reserve0);	  
		  //for (int i=0; i<tot_trajs; ++i){
		  //  string setx=to_string(i);
		  //  vec lat_traj1 = read_nc_day("lat", field , N_traj, i_t, "set"+setx, nytraj);
		  //  vec lon_traj1 = read_nc_day("lon", field , N_traj, i_t, "set"+setx, nytraj);
		  //  vec_i ke_traj1 = read_nc_day_i("key", field , N_traj, i_t, "set"+setx, nytraj);
		    
		  //  lat_traj.insert( lat_traj.end(), lat_traj1.begin(), lat_traj1.end() );
		  //  lon_traj.insert( lon_traj.end(), lon_traj1.begin(), lon_traj1.end() );
		  //  ke_traj.insert( ke_traj.end(), ke_traj1.begin(), ke_traj1.end() );
		 // }

 
		  //cout << "traj loaded" << '\n';
		  //cout << lat_traj.size() << '\n';
		}
		             
		//cout << "ok2"<< endl;
		//cout << lat_traj.size() << endl;
		int n_B = B_vec.size();
		n_part_vector.push_back(n_B);
		
		//robin_hood::unordered_map<int,int> seen;
		//for (int j = 0; j < (int)free_keys.size(); ++j) {
    		//	auto it = seen.find(free_keys[j]);
    		//	if (it != seen.end())
        	//		cout << "DUPLICATE PID in free_keys at t=" << t
             	//		<< ": pid=" << free_keys[j]
             	//		<< " at positions " << it->second << " and " << j << endl;
    		//	else
        	//		seen[free_keys[j]] = j;
		//}

		//robin_hood::unordered_map<int,int> seen1;
                //for (int j = 0; j < (int)p_id_vec.size(); ++j) {
                //        auto it = seen1.find(p_id_vec[j]);
                //        if (it != seen1.end())
                //                cout << "DUPLICATE PID in p_id_vec at t=" << t
                //                << ": pid=" << p_id_vec[j]
                //                << " at positions " << it->second << " and " << j << endl;
                //        else
                //                seen1[free_keys[j]] = j;
                //}

		// initiate follow particles in the before last year each month
		if (t>=start_save0 && t < start_save && follow_parts=="1"){
			int elapsed = t - start_save0;
			int month = -1;

			if      (elapsed == 0)        month = 0;
			else if (elapsed == 31*24)    month = 1;
			else if (elapsed == 59*24)    month = 2;
			else if (elapsed == 90*24)    month = 3;
			else if (elapsed == 120*24)   month = 4;
			else if (elapsed == 151*24)   month = 5;
			else if (elapsed == 181*24)   month = 6;
			else if (elapsed == 212*24)   month = 7;
			else if (elapsed == 243*24)   month = 8;
			else if (elapsed == 273*24)   month = 9;
			else if (elapsed == 304*24)   month = 10;
			else if (elapsed == 334*24)   month = 11;
		
			if (month >= 0) {
                   		cout << "month: " << month << '\n';
				//uniform_int_distribution<int> distribution_int(0,n_B-1);
                   		int n_to_follow_month=n_to_follow/12;
				int offset_id = month * n_to_follow_month;

				vector<int> indices(n_B);
    				iota(indices.begin(), indices.end(), 0);
    				shuffle(indices.begin(), indices.end(), generator);
				int n_selected = 0;
				
				//std::mt19937 gen(12345);
				//std::uniform_int_distribution<int> dist(0, n_B - 1)	
				
				for (int ia = 0; ia < n_B && n_selected < n_to_follow_month; ++ia) {
				//for (int ia=0; ia<n_to_follow_month; ++ia) {
                           		int ja= indices[ia]; //distribution_int(generator);
					//int ja=dist(gen);
					//int ida = ia + offset_id;
					int pida=p_id_vec[ja];
					
					// Already selected in an earlier month?
            				if (selected_pid.find(pida) != selected_pid.end()) continue;
					if (tracked_pids.find(pida) != tracked_pids.end()) continue;
					
					int ida = n_selected + offset_id;
					// New particle
            				selected_pid.insert(pida);
					tracked_pids.insert(pida); 

                           		alives.push_back(ida);
                           		alives_pid.push_back(pida);
                           		//for (int t=0; t<29196; ++t){
                           		follow_part_lat[ida].push_back(lt_vec[ja]);
                           		follow_part_lon[ida].push_back(lo_vec[ja]);
                           		follow_part_sp[ida].push_back(sp_id_vec[ja]);
                           		follow_part_pid[ida].push_back(p_id_vec[ja]);
			   		int loco = ke_vec[ja];
                           		follow_part_N[ida].push_back(Nut_vec1[loco]);
                           		follow_part_T[ida].push_back(Temp_vec1[loco]);
                           		follow_part_L[ida].push_back(Rad_vec1[loco]);
			   		follow_part_ke[ida].push_back(loco);
					follow_part_month[ida] = month;
					follow_part_current_pid[ida]=p_id_vec[ja];
					follow_part_B[ida].push_back(B_vec[ja]);
					n_selected++;
				}
                   	}
                }
		
		//for (int id=0; id<n_B; ++id) {
		//  int kei=ke_vec[id];
		//  float lt=lt_vec[id];
		//  float lo=lo_vec[id];

		//  double mid_step=20000.;
                //  double step_d=40000.;
                //  int lat_loc = std::round((lt - mid_step) / step_d);
                //  int lon_loc = std::round((lo - mid_step) / step_d);

                //  lat_loc = std::clamp(lat_loc, 0, 145 - 1);
                //  lon_loc = std::clamp(lon_loc, 0, 125 - 1);

                //  int key_check = lon_loc * 145 + lat_loc;

                //  if (key_check != kei) {
               //     std::cout << "Initial0 Mismatch at i=" << id
                 //     << " key=" << kei
                 //     << " key_check=" << key_check
                 //     << " lat=" << lt
                 //     << " lon=" << lo
                 //     << " lat_loc=" << lat_loc
                 //     << " lon_loc=" << lon_loc
                 //     << std::endl;
                 //}

		//}
		//cout << "okoo-2" << endl;
		// Global statistics of environment
                buffer << "Number of particles:" << '\n';
                buffer << n_B << '\n';
		//cout << "Mean NK:" << '\n';
                //cout << sum_NK/n_B << '\n';
                //cout << "Available nutrients:" << '\n';
                //cout << sum_N << '\n';
                //cout << "Total biomass:" << '\n';
                //cout << follow_B[t] << '\n';

		// Construct "predator" vector (considered as the load of a grid point of size step1)
		auto P_mat_vec_output = construct_P_mat_vec(lenlt1, lenlo1,ke_vec, B_vec,Zo_vec,chl_vec, step1);
		//cout << "preds constructed" << '\n';
		auto P_mat_vec = move(P_mat_vec_output.P_mat_v); 
		auto Z_mat_vec = move(P_mat_vec_output.Z_mat_v);
		auto NP_mat_vec = move(P_mat_vec_output.NP_mat_v);
		auto CHL_mat_vec= move(P_mat_vec_output.chl_mat_v);
		//for (int i=0; i<10; ++i){
		//	cout << "CHL" << endl;
		//	cout << CHL_mat_vec[i] << endl;
		//	cout << "N" << endl;
		//	cout << P_mat_vec[i] << endl;
		//	cout << "C" << endl;
		//	cout << P_mat_vec[i]*106*12/16 << endl;
		//	cout << "C/CHL" << endl;
		//	cout << (P_mat_vec[i]*106*12/16)/CHL_mat_vec[i] << endl;
		//}
		// Construct environmental vectors (environmental parameters of each particles)
		// & Follow total biomass and individual species biomass
		robin_hood::unordered_map<int, vec> species_map=initiate_species_map(lenlt1*lenlo1, n_species_tot);
		robin_hood::unordered_map<int, vec> species_map_chl=initiate_species_map(lenlt1*lenlo1, n_species_tot);	
		const clock_t bt1 = clock();
		auto env_vecs = construct_env_vecs(t, n_species_tot,lenlt1,lenlo1,ke_vec,sp_id_vec,lt_vec,lo_vec,B_vec,chl_vec, step, step0,step1,P_mat_vec,Z_mat_vec,CHL_mat_vec, NP_mat_vec,Nut_vec1,Temp_vec1,Rad_vec1, SSD_vec1, MLD_vec1, species_map,species_map_chl ,follow_B_species,follow_B_species_s ,follow_B_species_n,follow_B_species_transects,indexes_transects_set,transects_mapping,follow_B, Zo_vec, follow_Z, follow_Z_n, follow_Z_s, follow_Z_transects);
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
		
		//cout << "n part" << "\n";
		//cout << n_B << endl;	
		//if (t>0){
                //        for (int j=0; j<2; j++){
                //                cout << B_vec[j] << endl;
		//		cout << NK_vec[j] << endl;
		//		cout << P_mat_vec[j] << endl;
		//		cout << Z_mat_vec[j] << endl;
		//	        cout << P_vec[j] << endl;
		//		cout << NP_vec[j] << endl;
		//		cout << "\n" << endl;	
                //        }
                //}
		//cout << "\n" << endl;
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
		//cout << "okoo-1" << endl;
		//cout << "vol ref" << endl;
		//cout << volume_reference << endl;
//		if (t>0){
//			for (int j=0; j<B_vec.size(); j++){
//				cout << B_vec[j] << endl;	
//			}
//		}
		
		  auto growth_output = run_parallel_growth(t,B_vec, chl_vec, Zo_vec, NP_mat_vec,chl_t_vec, T_vec, To_vec, NK_vec, S_vec, M_vec, R_vec,sp_id_vec, mu_max_vec, alpha_all, P_vec, Z_vec, Nc_vec, N_vec, lt_vec, lo_vec, p_id_vec,ke_vec,lenlt1, lenlo1, step_phy, ke_unique, n_species_tot1, n_B,L_lim, SS_lim, tauT, AT, TN, BT, bT,d, g, c_z, d_z, d_z2, kz, Kc,e_w, e_p, theta_max, dt_bio,thresh_dup, thresh_death, Trsprt, CC, step0, GT, volume_reference, Qns_all);
		// ----------------------- Retrieve results -----------------------
		//cout << "okoo" << endl;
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
		//cout << "ndeaths" << endl;
                //cout << deaths.size() << endl;
		//cout << "okoo0" << endl;
		//growth_output = output_growth();

		//if (t>0){
                //        for (int j=0; j<2; j++){
                //                cout << B_vec[j] << endl;
                //                cout << NK_vec[j] << endl;
                //                cout << P_mat_vec[j] << endl;
                //                cout << Z_mat_vec[j] << endl;
                //                cout << P_vec[j] << endl;
                //        }
                //}
                //cout << "\n" << endl;

		//cout << "deaths"<< endl;
		//if (t==0){
		//	for (int j=0; j<10; j++){
		//		cout << deaths[j] << endl;
		//	}
		//}


		int n_free=free_keys.size();
		int n_tot=0;
		vec_f latits(n_free, 0);
                vec_f longis(n_free, 0);				
		vec_i kes(n_free, 0);
		int reboot=0;
		//cout << "okoo1" << endl;	
		// Construct vectors of available trajectories positions
		if (t%t_loop != 0  or t==t1){ // t%t_loop != 0 or t==0 && t!=48
		  //n_free = free_keys.size();
		  //cout << "Number of available trajectories" << '\n';
		  //cout << n_free << '\n';
		  n_tot =n_free+n_B;
		  //cout << "Total trajectories" << '\n';
		  //cout << n_tot << '\n';
		  if (Trsprt==1 && t%step_phy==0 && t!=t1){
		    transform(free_keys.begin(), free_keys.end(), latits.begin(), [lat_traj](size_t id) {return lat_traj[id];});
		    transform(free_keys.begin(), free_keys.end(), longis.begin(), [lon_traj](size_t id) {return lon_traj[id];});
		    transform(free_keys.begin(), free_keys.end(), kes.begin(), [ke_traj](size_t id) {return ke_traj[id];});
		  }
		  //cout << "okoo2" << endl;
		} else if (t%t_loop==0 && t!=t1){ //&& t != 0 || t==48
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
		  cout << "yes" << endl;
		  //cout << "ook0" << endl;
		  //cout << n_free << endl;

                  cout << "Number of available trajectories" << '\n';
                  cout << n_free << '\n';
		  reboot=1;
		}
		//cout << "ok5" << endl;
		// Partition available position in a grid of step 'step0'
		robin_hood::unordered_map<int, vec_f> lat_dict;
                robin_hood::unordered_map<int, vec_f> lon_dict; 
                robin_hood::unordered_map<int, vec_i> pid_dict;
		if ((Trsprt == 1 && t % step_phy == 0 && t!=t1) || (t % t_loop == 0 && Trsprt == 1 && t!=t1)){ //&& t!=0 && t!=0
		//if (Trsprt==1 & t%step_phy==1 & t!=0 or t%t_loop==0 & Trsprt==1 ){ //t%t_loop==0 & Trsprt==1 & t!=0
		  auto start1 = std::chrono::high_resolution_clock::now();
		  result mapping;
		  if (tot_trajs!=1){
		    mapping=pos_mapping_bis(latits, longis, free_keys, kes);
		  } else{
		    mapping=pos_mapping_parallel(latits, longis, free_keys, kes);
		  }
		    //MPI_Init(&argc, &argv);
                  //auto mapping=pos_mapping_mpi(latits, longis, free_keys, kes, MPI_COMM_WORLD);
		  //MPI_Finalize();	
		  //cout << "ook" << endl;	  
		  //cout << "Time for position partitioning" << endl;

		  buffer <<  "Time for position partitioning" << '\n';		
		  auto end1 = std::chrono::high_resolution_clock::now();
                  std::chrono::duration<double> elapsed1 = end1 - start1;
                  buffer << elapsed1.count() << '\n';
		  //cout << elapsed1.count() << endl;

		  lat_dict = mapping.lt_dict;
		  lon_dict = mapping.lo_dict;
		  pid_dict = mapping.p_id_dict;
		}
			
		//rebooting trajectories if no more trajectories available (t%365*n_years_loop/dt_bio=0) for simulation > 20 years
		if (t%t_loop==0  && Trsprt==1 && t !=t1){ // && t != 0 || t==48
		  //display_vector(alives);
		  //cout << ' ' << '\n';
		  //display_vector(alives_pid);
                  buffer << "rebooting" << '\n';
		  //auto failed_reboot=reboot_trajectories(t,lenlo0, lenlt0,free_keys,ke_vec,p_id_vec,lt_vec, lo_vec, lat_dict, lon_dict, pid_dict, step0);
		  auto failed_reboot=reboot_trajectories_parallel(t,lenlo1, lenlt1,free_keys,ke_vec,p_id_vec,lt_vec, lo_vec, lat_dict, lon_dict, pid_dict, follow_part_pid, follow_part_current_pid, tracked_pids,p_id_rep, step0);
		  reboot_fail_update(failed_reboot,mu_max_vec,B_vec,chl_vec ,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec,P_vec, N_vec,NK_vec,T_vec ,R_vec, S_vec, M_vec, ke_vec,Zo_vec, GT);
		  n_free = free_keys.size();
		  buffer << "n free after reboot" << n_free << '\n';
		  
		  n_B=p_id_vec.size();

		  buffer << "n part after reboot" << n_B << '\n';

		  //for (int j = 0; j < n_B; ++j) {
    		  //	int pid = p_id_vec[j];
		  //	if (std::abs(lt_vec[j] - lat_traj[pid]) > 1e-10) {
	          //		cout << "error reboot" << endl;
		//		cout << "j = " << j 
		//		<< " pid = " << pid
		//		<< " lt_vec = " << lt_vec[j]
		//		<< " lat_traj = " << lat_traj[pid]
		//		<< endl;
		//	}
		  //}
		  
		  buffer << "Total reboot fail: " << '\n';
		  buffer << failed_reboot.size() << '\n';
		  buffer << "rebooting done" << '\n';
		  //cout << "n_free:" << '\n';
		  //cout << n_free << '\n';
		  //cout << "n_particules:" << '\n';
                  //cout << n_B << '\n';
                  vec_f latits(n_free, 0);
                  vec_f longis(n_free, 0);
                  vec_i kes(n_free, 0);
		  
                  transform(free_keys.begin(), free_keys.end(), latits.begin(), [lat_traj](size_t id) {return lat_traj[id];});
                  transform(free_keys.begin(), free_keys.end(), longis.begin(), [lon_traj](size_t id) {return lon_traj[id];});
                  transform(free_keys.begin(), free_keys.end(), kes.begin(), [ke_traj](size_t id) {return ke_traj[id];});
                  result mapping;
		  if (tot_trajs!=1){
                    mapping=pos_mapping_bis(latits, longis, free_keys, kes);
                  } else{
                    mapping=pos_mapping_parallel(latits, longis, free_keys, kes);
                  }
		  lat_dict = mapping.lt_dict;
                  lon_dict = mapping.lo_dict;
                  pid_dict = mapping.p_id_dict;
	 
		  

                }

		//obsolete and not working (random death)
		//cout << ' ' << '\n';	
		//display_vector(follow_part_pid[0]);
		//cout << ' ' << '\n';
		
		//binomial_distribution<int> distribution(n_B,d);
		//int n_deads = distribution(generator);
		//vec_i ind_deads;
		//uniform_int_distribution<int> distribution_int0(0,n_B-1);
		//display_vector(follow_part_pid[0]);
		//for (int j=0; j<n_deads; ++j){
    			//int v1 = rand() % n_B;
    		//	int v1 = distribution_int0(generator);
		//	ind_deads.push_back(v1);
		//}
		//display_vector(follow_part_pid[0]);

		//const clock_t bt = clock();	
		//Growth of each particles and find the one that reproduce
		//struct output_growth{vec repro_mu;vec_i repro_sp_id;vec repro_Nc;vec repro_B;vec repro_Zo;vec repro_To;vec_i repro_gri;vec_i deaths;vec lt_rep;vec lo_rep;vec_i p_id_rep;vec_s ke_rep; robin_hood::unordered_map<int, double> Ztr_dict;};
		//output_growth growth_vecs;	
		//#pragma omp parallel
    		//{
		//cout << "ok1"<< endl;
		//cout << "ok5" << endl;
//		auto growth_vecs = growth(t,lenlo0, lenlt0,step_phy,ke_unique,n_species_tot1, n_B,L_lim,SS_lim,tauT,AT,TN,BT,bT,d,g,c_z,d_z,d_z2,kz,Kc,e_w,e_p,theta_max,dt_bio,thresh_dup,thresh_death,T_vec,To_vec,NK_vec,S_vec,M_vec,R_vec,sp_id_vec,mu_max_vec,alpha_all,P_vec,Z_vec,Zo_vec,NP_vec,Nc_vec,N_vec,B_vec, chl_vec,lt_vec,lo_vec,p_id_vec, ke_vec,NP_mat_vec ,Trsprt, CC, step0, GT, volume_reference, Qns_all);	
		//}
		//cout << "ok6" << endl;
		//cout << "ok" << '\n';
		//display_vector(follow_part_lat[0]);
//		vec repro_mu=growth_vecs.repro_mu;
//		vec_i repro_sp_id=growth_vecs.repro_sp_id;
//		vec repro_Nc=growth_vecs.repro_Nc;
//		vec repro_B=growth_vecs.repro_B;
//		vec repro_chl=growth_vecs.repro_chl;
//		vec repro_Z=growth_vecs.repro_Zo;
//		vec repro_To=growth_vecs.repro_To;
		//vec_i &repro_gri=growth_vecs.repro_gri;
//		vec_i deaths=growth_vecs.deaths;
//		vec lt_rep=growth_vecs.lt_rep;
//		vec lo_rep=growth_vecs.lo_rep;;
//		vec_i p_id_rep=growth_vecs.p_id_rep;
//		vec_i ke_rep=growth_vecs.ke_rep;
//		robin_hood::unordered_map<int, double> Ztr_dict=growth_vecs.Ztr_dict;
		//cout << "time for growth:"<< '\n';
		//cout << float( clock () - bt ) /  CLOCKS_PER_SEC << '\n';
		//cout << ke_rep.size() << endl;
		//cout << lo_rep.size() << endl;
		//cout << lt_rep.size() << endl;
		if (Trsprt==1 && t%step_phy==0 && t!=t1){ // & t!=0
		  // Reproduction (duplication of particles)
		  //const clock_t begin_time0 = clock();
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
		  int n_update=reproduction_update(failed_repros,free_keys,mu_max_vec,B_vec, chl_vec,Zo_vec,ke_vec,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec,deaths,repro_mu,repro_Nc,repro_B, repro_chl,repro_Z,repro_p_id_child,repro_p_id_parents,repro_sp_id,repro_lt,repro_lo, lt_rep, lo_rep,repro_To,ke_rep,to_remove, GT);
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
 
		  //cout << "p_id  = " << p_id_vec.size() << endl;
		  //cout << "lt    = " << lt_vec.size() << endl;
		  //cout << "lo    = " << lo_vec.size() << endl;
		  //cout << "B     = " << B_vec.size() << endl;
		  //cout << "chl   = " << chl_vec.size() << endl;
		  //cout << "Nc    = " << Nc_vec.size() << endl;
		  //cout << "mu    = " << mu_max_vec.size() << endl;
		  //cout << "ke    = " << ke_vec.size() << endl;

		  //cout << lat_traj[1] << '\n';
		  //for (int j = 0; j < p_id_vec.size(); ++j) {
                  //      int pid = p_id_vec[j];
                  //      if (std::abs(lt_vec[j] - lat_traj[pid]) > 150000) {
                  //              cout << "error before update" << endl;
                  //              cout << "j = " << j
                  //              << " pid = " << pid
                  //              << " lt_vec = " << lt_vec[j]
                  //              << " lat_traj = " << lat_traj[pid]
                  //              << endl;
                  //      }
                  //}

		  //for (int j = 0; j < repro_p_id_child.size(); ++j){
		  //  cout << "repro j pid= " << repro_p_id_child[j] << endl;
		  //}

		  // Update position (at the physical time step) and calculating fluxes between northern and southern gyre
		  updating_positions(n_update,p_id_vec,lt_vec,lo_vec,B_vec,ke_vec,lat_traj,lon_traj,ke_traj,flows1,flows2,flows3,flows4,flows1_p,flows2_p,flows3_p,flows4_p);
		  //cout << "ok8" << endl; 	  
		  // Update maps to follow particles
		  if (t>=start_save0 && t!=t1 && follow_parts=="1"){
		    int append=1;
		    //cout << "ooook1" << endl; 
		    follow_particles_update(reboot,alives_pid,alives,follow_part_lat,follow_part_lon,follow_part_sp,follow_part_pid,follow_part_T, follow_part_N, follow_part_L, follow_part_ke, follow_part_B,follow_part_current_pid, tracked_pids,deaths,repro_p_id_parents,repro_p_id_child,repro_lt,repro_lo,repro_sp_id,lt_rep, repro_B,lt_vec,lo_vec,sp_id_vec,p_id_vec,p_id_vec_copy, ke_vec,Nut_vec1,Temp_vec1,Rad_vec1,ke_rep,B_vec,t, n_trajs_tot, append);		
		  
		    //cout << "ooook2" << endl;
		  }
		} else {
		  // only remove dead particles when there is no transport (no duplication of particles) or in a biological time step
		  //const clock_t bt3 = clock();
		  //cout << "okoo2" << endl;
		  vec_i p_id_vec_copy= p_id_vec;
		  deaths_update(deaths,free_keys,mu_max_vec,B_vec,chl_vec,Nc_vec,p_id_vec,sp_id_vec,lt_vec,lo_vec,To_vec, Zo_vec,ke_vec, GT);
		  //cout << "okoo3" << endl;
		  //cout << "ok9" << endl;
		  //cout << "time deaths:" << '\n';
                  //cout << float( clock () - bt3 ) /  CLOCKS_PER_SEC << '\n';		  
		  // redistribute zooplankton biomass of dead cells
		  //const clock_t bt4 = clock();
		  //cout << "okoo4" << endl;
		  if (GT=="2" | GT=="3" | GT=="4" | GT=="5"){
		  	redistribute_zoo(Zo_vec, Ztr_dict, ke_vec, NP_mat_vec);
		  }
		  //cout << "okoo5" << endl;
		  //cout << "ok10" << endl;
		  //cout << "time redistrib:" << '\n';
                  //cout << float( clock () - bt4 ) /  CLOCKS_PER_SEC << '\n';
		  //display_vector_i(deaths);
		  //cout << "\n" << '\n';
		  //const clock_t bt5 = clock();
		  if (Trsprt==1 && t>=start_save0 && follow_parts=="1"){
		    vec repro_lt={-1};
                    vec repro_lo={-1};
                    vec to_remove={-1};
                    vec_i failed_repros={-1};
                    vec_i repro_p_id_parents={-1};
                    vec_i repro_p_id_child={-1};
		    int append1=0;
                    //vec_i p_id_vec_copy= p_id_vec;
                    //cout << "ooook1.1" << endl;
		    follow_particles_update(reboot,alives_pid,alives,follow_part_lat,follow_part_lon,follow_part_sp,follow_part_pid,follow_part_T, follow_part_N, follow_part_L, follow_part_ke, follow_part_B, follow_part_current_pid,tracked_pids, deaths,repro_p_id_parents,repro_p_id_child,repro_lt,repro_lo,repro_sp_id,lt_rep,repro_B,lt_vec,lo_vec,sp_id_vec,p_id_vec,p_id_vec_copy,ke_vec,Nut_vec1,Temp_vec1,Rad_vec1,ke_rep,B_vec,t, n_trajs_tot, append1); 
                    //cout << "ooook2.1" << endl;
		    //cout << "ok11" << endl;
		  }
		  //cout << "okoo6" << endl;
		  //cout << "time follow:" << '\n';
                  //cout << float( clock () - bt5 ) /  CLOCKS_PER_SEC << '\n';
		  //cout << "Number of particle dying:" << '\n';
                  //cout << deaths.size() << '\n';
                }
		//saving species matrix (for the last year of simulation)
		if (t%step_save==1 & t>=start_save & t<=start_save+365*24){
			int ntot_to_save=n_species_tot+1; //+1 for zooplankton
//			robin_hood::unordered_map<int, vec> species_map1=initiate_species_map((lenlt/2)*(lenlo/2), ntot_to_save);
//			for (int j=0; j<ntot_to_save; ++j){
//		  		for (int i=0; i<lenlo1*lenlt1; ++i){
//					int ilt = i%lenlt1;
//					int ilo = floor(i/lenlt1);
					//int ilo = i%lenlo1;
					//int ilt = floor(i/lenlo1);
//					int n_ilo=floor(ilo/2);
//					int n_ilt=floor(ilt/2);
//
//					int nind= n_ilo*(lenlt/2) + n_ilt;
//					if (j<(ntot_to_save-1)){
//						if (ilo==lenlo1-1 and ilt==lenlt1-1){
//							species_map1[j][nind] += species_map[j][i];// corner point is m0/S
//						} else if (ilo==lenlo1-1 or ilt==lenlt1-1) {
//							species_map1[j][nind] += species_map[j][i]/2; // upper borders are now m0/2S (last grid point is smaller)
//						} else {
//							species_map1[j][nind] += species_map[j][i]/4; // grid size is divided by 2 so m0/S is now m0/4S
//						}
//					} else if (j==(ntot_to_save-1)){
//						if (ilo==lenlo1-1 and ilt==lenlt1-1){
//                                                      species_map1[j][nind] += Z_mat_vec[i];// corner point is m0/S
//                                              } else if (ilo==lenlo1-1 or ilt==lenlt1-1) {
//                                                        species_map1[j][nind] += Z_mat_vec[i]/2; // upper borders are now m0/2S (last grid point is smaller)
//                                                } else {
//						//cout << Z_mat_vec[i]/2 << '\n';
//                                                	species_map1[j][nind] += Z_mat_vec[i]/4; // grid size is divided by 2 so m0/S is now m0/4S
//                                                }	
//					}
//				}
//			}	
			ofstream file;
			file.open("species_matrices/spec_mat_"+t_str+"_"+suffix+".txt");
//  			for (int i=0; i<(lenlo/2)*(lenlt/2); ++i){
			for (int i=0; i<lenlo1*lenlt1; ++i){
				for (int j=0; j<n_species_tot; ++j){
        				file << species_map[j][i];
        				file << " ";
				}
				file << "\n";
  			}	
  			file.close();

			ofstream file_chl;
                        file_chl.open("chl_matrices/chl_mat_species_"+t_str+"_"+suffix+".txt");
//                      for (int i=0; i<(lenlo/2)*(lenlt/2); ++i){
                        for (int i=0; i<lenlo1*lenlt1; ++i){
                                for (int j=0; j<n_species_tot; ++j){
                                        file_chl << species_map_chl[j][i];
                                        file_chl << " ";
                                }
                                file_chl << "\n";
                        }
                        file_chl.close();

			ofstream file_c;
			file_c.open("chl_matrices/chl_mat_"+t_str+"_"+suffix+".txt");
			for (int i=0; i<lenlo1*lenlt1; ++i){
				file_c << CHL_mat_vec[i];
				file_c << " ";
			}
			file_c.close();
			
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
		if (t % block_time == 0  && t!=t1) { // && t!=0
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
//		if (t % 200 == 0) {
  //      		cout << buffer.str();
    //    		buffer.str("");  // clear content
      //  		buffer.clear();  // reset error flags
    	//	}		
		//cout << "okoo7" << endl;

	}
	//cout << buffer.str();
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
//	ofstream file1;
//	file1.open("follow_B_species_"+suffix+".txt");
//        for (int i=0; i<n_species_tot; ++i){
//		for (int t=0; t<n_steps; ++t){
//			double value = follow_B_species[i][t];
//			file1 << value;
//			file1 << " ";
//		}
//		file1 << "\n";
//        }
//        file1.close();
//        ofstream file2;
//        file2.open("follow_B_species_s_"+suffix+".txt");
//        for (int i=0; i<n_species_tot; ++i){
//                for (int t=0; t<n_steps; ++t){
//                        double value = follow_B_species_s[i][t];
//                        file2 << value;
//                        file2 << " ";
//                }
//                file2 << "\n";
//        }
//        file2.close();
//        ofstream file3;
//        file3.open("follow_B_species_n_"+suffix+".txt");
//        for (int i=0; i<n_species_tot; ++i){
//                for (int t=0; t<n_steps; ++t){
//                        double value = follow_B_species_n[i][t];
//                        file3 << value;
//                        file3 << " ";
//                }
//                file3 << "\n";
//        }
//        file3.close(); 	
	//writing follow files (trajectories)
	write_follow_file("follow_part_lat", suffix,follow_part_lat);
	write_follow_file("follow_part_lon", suffix,follow_part_lon);
	write_follow_file_i("follow_part_sp", suffix,follow_part_sp);
        write_follow_file_i("follow_part_pid", suffix,follow_part_pid);
	write_follow_file("follow_part_T", suffix,follow_part_T);
	write_follow_file("follow_part_N", suffix,follow_part_N);
	write_follow_file("follow_part_L", suffix,follow_part_L);
	write_follow_file_i("follow_part_ke", suffix,follow_part_ke);
	write_follow_file("follow_part_B", suffix,follow_part_B);
	write_follow_file_bis("follow_part_month", suffix,follow_part_month);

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
