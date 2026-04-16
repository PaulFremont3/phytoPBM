#include <vector>    // For vector types
#include <cmath>     // For math functions like abs, pow, exp, etc.
#include <string>    // If you use GT and CC as strings
#include <algorithm> // If you use std::abs, std::max, etc.
#include <omp.h>

using namespace std;

typedef vector<int>   vec_i;

using namespace std;

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT0_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep);
        gr_z_vec[i] = 0;
	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]) ;
	d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep;
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT1_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps,
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * P_vec[i]);
        gr_z_vec[i] = 0;
	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
        d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep+ g*t_dep*P_vec[i];
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT2_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        //double Zstar = (g * t_dep * c_z * NK_vec[i] - d_z) / d_z2;
        //double net_d = d * t_dep + g * t_dep * Zstar;

        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i]);
        gr_z_vec[i] =  (c_z * g * t_dep * P_vec[i] - d_z);
	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]) ;
	d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep + g * t_dep*Z_vec[i];
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT3_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        //double Zstar = (g * t_dep * c_z * NK_vec[i] - d_z) / d_z2;
        //double net_d = d * t_dep + g * t_dep * Zstar;

        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i]);
        gr_z_vec[i] =  (c_z * g * t_dep * P_vec[i] - d_z * t_dep - d_z2 * t_dep * Z_vec[i]);
	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]) ;
	d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep + g * t_dep * Z_vec[i];
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT4_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps, 
                                                                          const std::vector<double>& Z_vec, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        double holling_1 = P_vec[i] / (kz + P_vec[i]);
        //double Zstar = (g * t_dep * holling_1 * c_z * NK_vec[i] - d_z) / d_z2;
        //double net_d = d * t_dep + g * t_dep * Zstar * holling_1;

        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i] * holling_1);
        gr_z_vec[i] =  (c_z * g * t_dep * P_vec[i] * holling_1 - d_z * t_dep - d_z2 * t_dep * Z_vec[i]);
    	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] ) ;
	d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep + g * t_dep * Z_vec[i] * holling_1;
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double> , std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT5_CC0(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec, 
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps, 
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec, 
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
									  const std::vector<double>& T_deps,
									  const std::vector<double>& Z_vec, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g, 
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT, 
                                                                          double AT, double TN) {
    std::vector<double> gr_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_z_vec(mu_max_vec.size(), 0.0);
    std::vector<double> gr_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_vec_chl(mu_max_vec.size(), 0.0);
    std::vector<double> d_zoops(mu_max_vec.size(), 0.0);
    for (int i = 0; i < mu_max_vec.size(); ++i) {
        // Calculate tau
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double tau = 1;

        tau = tau * NK_vec[i] / (Kc * (control_mus[i] - d));

        // Growth Rate Calculation
        double holling_2 = pow(P_vec[i], 2) / (kz + pow(P_vec[i], 2));
        //double Zstar = (g * t_dep * holling_2 * c_z * NK_vec[i] - d_z) / d_z2;
        //double net_d = d * t_dep + g * t_dep * Zstar * holling_2;

        gr_vec[i] =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i] * holling_2);
        gr_z_vec[i] =  (c_z * g * t_dep * P_vec[i] * holling_2 - d_z * t_dep - d_z2 * t_dep * Z_vec[i]);
	gr_vec_chl[i] = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]) ;
	d_vec_chl[i] = P_vec[i] / (tau * Kc)+ d * t_dep + g * t_dep * Z_vec[i] * holling_2;
    }

    return {gr_vec, gr_z_vec, gr_vec_chl, d_vec_chl, d_zoops};  // Return both growth rates and z values
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT0_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(mu_max_vec.size(), 0.0);
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double net_d = d * t_dep;
//        double R_star = control_Ncs.at(ke_vec[i]) * net_d / (control_mus[i] - net_d);
        double a = abs(NK_vec[i]);
        double b = Kc * (control_mus[i] - d * t_dep);
        double tau = abs(a / b);
        
        // Calculate GR and GR_z
        double gr =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep);  
        GRs[i] = gr;
        GR_zs[i] = 0.0;
	GR_chls[i] =(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] );
	D_chls[i]= P_vec[i] / (tau * Kc)+d * t_dep;
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT1_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& control_Ncs,
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(mu_max_vec.size(), 0.0);
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double net_d = d * t_dep + g * t_dep * NK_vec[i];
        double a = abs(NK_vec[i]);
        double b = Kc * (control_mus[i] - d * t_dep - g * t_dep * abs(NK_vec[i]));
        double tau = abs(a / b);

        // Calculate GR and GR_z
        double gr =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * P_vec[i]);
        GRs[i] = gr;
        GR_zs[i] = 0.0;
	GR_chls[i] =(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
	D_chls[i]=P_vec[i] / (tau * Kc)+d * t_dep+g * t_dep * P_vec[i];
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}

std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT2_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec,
                                                                          const std::vector<double>& control_Ncs,
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(mu_max_vec.size(), 0.0);
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double Zstar = (g * t_dep * c_z * NK_vec[i] - d_z) / d_z2;
        double net_d = d * t_dep + g * t_dep * Zstar;
        double a = NK_vec[i];
        double b = Kc * (control_mus[i] - net_d);
        double tau = abs(a / b);

        // Calculate GR and GR_z
        double gr = (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i]);  
        GRs[i] = gr;
        GR_zs[i] = (c_z * g * t_dep * P_vec[i] - d_z);
	GR_chls[i] =(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
	D_chls[i]=P_vec[i] / (tau * Kc)+d * t_dep+g * t_dep * Z_vec[i];
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}


std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT3_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          const vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec,
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(mu_max_vec.size(), 0.0);
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double Zstar = (g * t_dep * c_z * NK_vec[i] - d_z) / d_z2;
        double net_d = d * t_dep + g * t_dep * Zstar;
        double a = abs(NK_vec[i]);
        double b = Kc * (control_mus[i] - net_d);
        double tau = abs(a / b);

        // Calculate GR and GR_z
        double gr =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i]);
        GRs[i] = gr;
        GR_zs[i] =  (c_z * g * t_dep * P_vec[i] - d_z * t_dep - d_z2 * t_dep * Z_vec[i]);
	GR_chls[i] =(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
	D_chls[i]=P_vec[i] / (tau * Kc)+ d * t_dep+g * t_dep * Z_vec[i];
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}


std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT4_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec,
                                                                          const std::vector<double>& control_Ncs,
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(NK_vec.size(), 0.0);
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
        double holling_1 = NK_vec[i] / (kz + NK_vec[i]);
        double Zstar = (g * t_dep * holling_1 * c_z * NK_vec[i] - d_z) / d_z2;
        double net_d = d * t_dep + g * t_dep * Zstar * holling_1;
        double a = abs(NK_vec[i]);
        double b = Kc * (control_mus[i] - net_d);
        double tau = abs(a / b);

        // Calculate GR and GR_z
	double holling_1_bis = P_vec[i] / (kz + P_vec[i]);
        double gr =  (mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i] - P_vec[i] / (tau * Kc) - d * t_dep - g * t_dep * Z_vec[i] * holling_1_bis); 
        GRs[i] = gr;
        GR_zs[i] =  (c_z * g * t_dep * P_vec[i] * holling_1_bis - d_z * t_dep - d_z2 * t_dep * Z_vec[i]);
	GR_chls[i] =(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
	D_chls[i]=P_vec[i] / (tau * Kc) + d * t_dep+g * t_dep * Z_vec[i]*holling_1_bis;
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}


std::tuple<std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>, std::vector<double>> calculate_gr_GT5_CC1(const std::vector<double>& mu_max_vec, const std::vector<double>& T_vec,
                                                                          const std::vector<double>& L_deps, const std::vector<double>& N_deps,
                                                                          const std::vector<double>& P_vec, const std::vector<double>& NK_vec,
                                                                          vec_i& ke_vec, const std::vector<double>& control_mus,
                                                                          const std::vector<double>& T_deps,
                                                                          const std::vector<double>& Z_vec, 
                                                                          const std::vector<double>& control_Ncs, 
									  double Kc, double d, double g,
                                                                          double c_z, double d_z, double d_z2, double kz, double tauT,
                                                                          double AT, double TN) {

    std::vector<double> GRs(NK_vec.size(), 0.0);
    std::vector<double> GR_zs(NK_vec.size(), 0.0);
    std::vector<double> GR_chls(NK_vec.size(), 0.0);
    std::vector<double> D_chls(NK_vec.size(), 0.0);
    std::vector<double> D_zoops(NK_vec.size(), 0.0);
    //#pragma omp parallel for
    for (size_t i = 0; i < NK_vec.size(); ++i) {
        //std::int key = ke_vec[i];
        //if (control_mus.find(key) == control_mus.end()) {
        //  cerr << "Key not found in control_mus: " << key << endl;
        //}
	double t_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN));
	double NK=NK_vec[i];
        //double Zstar = (g * t_dep * holling_2 * c_z * NK_vec[i] - d_z) / d_z2;
        //double Zstar = (g * t_dep * holling_2 * c_z - d_z) / d_z2;
	//double net_d = d * t_dep + g * t_dep * Zstar * holling_2;
        double net_d = d * t_dep; //+ g * t_dep * Zstar * holling_2/P;
	double a = NK;
        double b = Kc * (control_mus[i] - net_d);
        double epsilon = 0.01;
	double denom = (b > 0) ? b : epsilon;

	// compute tau (always positive)
	double tau = a / denom;
	
	//cout << P_vec[i] << endl;
	//cout << tau * Kc << endl;
        // Calculate GR and GR_z
	double P=P_vec[i];
	double holling_2=P*P / (kz*kz + P*P);
	double mum=mu_max_vec[i];
	double td=T_deps[i];
	double ld=L_deps[i];
	double nd=N_deps[i];
	double gr_g = mum * td * ld * nd;//T_deps[i] * L_deps[i] * N_deps[i];
	double Z_b=Z_vec[i];
	double gr = gr_g - P / (tau * Kc) - d * t_dep;
	D_chls[i]=  P / (tau * Kc) + d * t_dep;
	D_zoops[i]=g * t_dep * Z_b*holling_2;
	GRs[i] = gr;
        GR_zs[i] = (c_z * g * t_dep * holling_2 - d_z * t_dep - d_z2 * t_dep * Z_b);
	GR_chls[i] =gr_g; //(mu_max_vec[i] * T_deps[i] * L_deps[i] * N_deps[i]);
	//D_chls[i]=  P_vec[i] / (tau * Kc) + d * t_dep;//+g * t_dep * Z_vec[i]*holling_2_bis/P;
    	
    }

    return std::make_tuple(GRs, GR_zs, GR_chls, D_chls, D_zoops);
}




