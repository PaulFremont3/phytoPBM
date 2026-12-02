// Written by Paul Fremont
#include <mpi.h>
#include <omp.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <netcdf>
#include <random>
#include <set>
#include <string>
#include <unordered_set>
#include <vector>

#include "functions_growth.h"
using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;
typedef vector<double> vec;
typedef vector<float> vec_f;
typedef vector<int> vec_i;
typedef vector<string> vec_s;

vec read_file(const char*& filename) {
  ifstream ifile(filename, ios::in);
  // check to see that the file was opened correctly:
  if (!ifile.is_open()) {
    cerr << "There was a problem opening the input file!\n";
    cerr << filename;
    exit(1);  // exit or do additional error checking
  }
  double num = 0.0;
  vec output;
  // keep storing values from the text file so long as data exists:
  while (ifile >> num) {
    output.push_back(num);
  }
  return output;
}

void display_vector(const vector<double>& v) {
  copy(v.begin(), v.end(), ostream_iterator<double>(cout, " "));
}
void display_vector_i(const vector<int>& v) {
  copy(v.begin(), v.end(), ostream_iterator<double>(cout, " "));
}

int argmin(const vector<double>& v) {
  int min_index = min_element(v.begin(), v.end()) - v.begin();
  return min_index;
}

double mean_vec(const vector<double>& v) {
  double sum_ = std::accumulate(v.begin(), v.end(), 0.0);
  double mean_ = sum_ / v.size();
  return mean_;
}

template <typename T>
vector<double> linspace(T start_in, T end_in, int num_in) {
  vector<double> linspaced;

  double start = static_cast<double>(start_in);
  double end = static_cast<double>(end_in);
  double num = static_cast<double>(num_in);

  if (num == 0) {
    return linspaced;
  }
  if (num == 1) {
    linspaced.push_back(start);
    return linspaced;
  }

  double delta = (end - start) / (num - 1);

  for (int i = 0; i < num - 1; ++i) {
    linspaced.push_back(start + delta * i);
  }
  linspaced.push_back(end);  // I want to ensure that start and end
                             // are exactly the same as the input
  return linspaced;
}

double F(double y, double t) {
  double u = sqrt(pow(y, 2) + pow(t, 2)) -
             t * log((t + sqrt(pow(y, 2) + pow(t, 2))) / y);
  return u;
}

vec choose_nut(string season, string nut_field, string t) {
  string nut_file = "../Nutrients/Nutrients" + nut_field + season +
                    "/Nut_field" + nut_field + season + "_" + t + ".txt";
  const char* N_file = nut_file.c_str();
  vec nut_vec = read_file(N_file);
  return nut_vec;
}
vec choose_temp(string field_t, string t) {
  string temp_file = "../Temperature/Temp_field" + field_t + "/Temp_field" +
                     field_t + "_" + t + ".txt";
  const char* T_file = temp_file.c_str();
  vec temp_vec = read_file(T_file);
  return temp_vec;
}
vec choose_rad(string t) {
  string rad_file =
      "../Radiations/Rad_field_na_season1year/Rad_field_na_season1year_" + t +
      ".txt";
  const char* R_file = rad_file.c_str();
  vec rad_vec = read_file(R_file);
  return rad_vec;
}
vec choose_ssd(string t) {
  string ssd_file =
      "../SSD/SSD_field_na_season1year/SSD_field_na_season1year_" + t + ".txt";
  const char* S_file = ssd_file.c_str();
  vec ssd_vec = read_file(S_file);
  return ssd_vec;
}
vec choose_mld(string t) {
  string mld_file = "../MLD/MLD_na_" + t + ".txt";
  const char* M_file = mld_file.c_str();
  vec mld_vec = read_file(M_file);
  return mld_vec;
}

vec choose_pos(string type, string field, string N_traj, string t, string set) {
  string pos_file = "../Trajectories/trajectories" + field + "_" + N_traj +
                    "_" + set + "/double_gyre" + field + "_" + type + "_" + t +
                    "_" + set + ".txt";
  // cout << pos_file << endl;
  const char* P_file = pos_file.c_str();
  vec pos_vec = read_file(P_file);
  return pos_vec;
}

// Function to read trajectory data
void read_trajectory_file(const std::string& field, const std::string& N_traj,
                          const std::string& t, std::vector<float>& lat_traj,
                          std::vector<float>& lon_traj,
                          std::vector<int>& ke_vec) {
  try {
    // Build filename
    std::string filename =
        "../Trajectories/trajectories" + field + "_" + N_traj + "_" + t + ".nc";

    // Open NetCDF file (read-only)
    NcFile dataFile(filename, NcFile::read);

    // Get variable handles
    NcVar latVar = dataFile.getVar("lat");
    NcVar lonVar = dataFile.getVar("lon");
    NcVar keyVar = dataFile.getVar("key");

    if (latVar.isNull() || lonVar.isNull() || keyVar.isNull()) {
      throw std::runtime_error("lat/lon/key not found in file: " + filename);
    }

    // Get number of trajectories
    NcDim trajDim = dataFile.getDim("trajectory");
    size_t nTraj = trajDim.getSize();

    // Resize vectors
    lat_traj.resize(nTraj);
    lon_traj.resize(nTraj);
    ke_vec.resize(nTraj);

    // Read data
    latVar.getVar(lat_traj.data());
    lonVar.getVar(lon_traj.data());
    keyVar.getVar(ke_vec.data());

  } catch (NcException& e) {
    std::cerr << "NetCDF error: " << e.what() << std::endl;
    throw;  // rethrow to handle higher up if needed
  }
}
vec read_nc_day(string type, string field, string N_traj, string t, string set,
                string ny) {
  string pos_file = "../Trajectories/trajectories" + field + "_" + N_traj +
                    "_" + set + "/double_gyre" + field + "_" + type + "_" +
                    set + "_" + ny + "_" + N_traj + "_" + t + ".nc";
  static const int NY = 2000000;
  float dataIn[NY];
  NcFile dataFile(pos_file, NcFile::read);
  // Retrieve the variable named "data"
  NcVar data = dataFile.getVar(type);
  data.getVar(dataIn);
  dataFile.close();
  vec dataOut(begin(dataIn), end(dataIn));
  return dataOut;
}
//
vec_i read_nc_day_i(string type, string field, string N_traj, string t,
                    string set, string ny) {
  string pos_file = "../Trajectories/trajectories" + field + "_" + N_traj +
                    "_" + set + "/double_gyre" + field + "_" + type + "_" +
                    set + "_" + ny + "_" + N_traj + "_" + t + ".nc";
  static const int NY = 2000000;
  int dataIn[NY];
  NcFile dataFile(pos_file, NcFile::read);
  // Retrieve the variable named "data"
  NcVar data = dataFile.getVar(type);
  data.getVar(dataIn);
  dataFile.close();
  vec_i dataOut(begin(dataIn), end(dataIn));
  return dataOut;
}

// ---------- Reading functions ----------
void read_nc_day_into(const std::string& type, float* dest, int ncid) {
  int varid;
  // Get variable ID
  int retval = nc_inq_varid(ncid, type.c_str(), &varid);
  if (retval != NC_NOERR) {
    nc_close(ncid);
    throw std::runtime_error("Variable not found: " + type + " (" +
                             nc_strerror(retval) + ")");
  }

  // Read the variable
  retval = nc_get_var_float(ncid, varid, dest);
  if (retval != NC_NOERR) {
    nc_close(ncid);
    throw std::runtime_error("Error reading variable: " + type + " (" +
                             nc_strerror(retval) + ")");
  }
}

void read_nc_day_i_into(const std::string& type, int* dest, int ncid) {
  int varid;
  // Get variable ID
  int retval = nc_inq_varid(ncid, type.c_str(), &varid);
  if (retval != NC_NOERR) {
    nc_close(ncid);
    throw std::runtime_error("Variable not found: " + type + " (" +
                             nc_strerror(retval) + ")");
  }

  // Read the integer variable
  retval = nc_get_var_int(ncid, varid, dest);
  if (retval != NC_NOERR) {
    nc_close(ncid);
    throw std::runtime_error("Error reading variable: " + type + " (" +
                             nc_strerror(retval) + ")");
  }
}

void load_trajectories_parallel(int tot_trajs, size_t block_size,
                                const std::string& field,
                                const std::string& N_traj,
                                const std::string& i_t,
                                const std::string& nytraj, vec_f& lat_traj,
                                vec_f& lon_traj, vec_i& ke_traj) {
  // Resize global vectors once
  lat_traj.resize(block_size * tot_trajs);
  lon_traj.resize(block_size * tot_trajs);
  ke_traj.resize(block_size * tot_trajs);

  // Store ncids for each set
  std::vector<int> ncid_lat(tot_trajs);
  std::vector<int> ncid_lon(tot_trajs);
  std::vector<int> ncid_key(tot_trajs);

  // --- Open all files serially ---
  for (int i = 0; i < tot_trajs; ++i) {
    std::string set_name = "set" + std::to_string(i);

    std::string lat_file = "../Trajectories_netcdf-3/trajectories" + field +
                           "_" + N_traj + "_" + set_name + "/double_gyre" +
                           field + "_lat_" + set_name + "_" + nytraj + "_" +
                           N_traj + "_" + i_t + ".nc";
    std::string lon_file = "../Trajectories_netcdf-3/trajectories" + field +
                           "_" + N_traj + "_" + set_name + "/double_gyre" +
                           field + "_lon_" + set_name + "_" + nytraj + "_" +
                           N_traj + "_" + i_t + ".nc";
    std::string key_file = "../Trajectories_netcdf-3/trajectories" + field +
                           "_" + N_traj + "_" + set_name + "/double_gyre" +
                           field + "_key_" + set_name + "_" + nytraj + "_" +
                           N_traj + "_" + i_t + ".nc";

    int retval = nc_open(lat_file.c_str(), NC_NOWRITE, &ncid_lat[i]);
    if (retval != NC_NOERR) {
      std::cerr << "Error opening lat file: " << nc_strerror(retval)
                << std::endl;
      throw std::runtime_error("Cannot open lat file");
    }

    retval = nc_open(lon_file.c_str(), NC_NOWRITE, &ncid_lon[i]);
    if (retval != NC_NOERR) {
      std::cerr << "Error opening lon file: " << nc_strerror(retval)
                << std::endl;
      throw std::runtime_error("Cannot open lon file");
    }

    retval = nc_open(key_file.c_str(), NC_NOWRITE, &ncid_key[i]);
    if (retval != NC_NOERR) {
      std::cerr << "Error opening key file: " << nc_strerror(retval)
                << std::endl;
      throw std::runtime_error("Cannot open key file");
    }
  }

// --- Fill vectors in parallel ---
#pragma omp parallel for
  for (int i = 0; i < tot_trajs; ++i) {
    size_t offset = i * block_size;

    read_nc_day_into("lat", lat_traj.data() + offset, ncid_lat[i]);
    read_nc_day_into("lon", lon_traj.data() + offset, ncid_lon[i]);
    read_nc_day_i_into("key", ke_traj.data() + offset, ncid_key[i]);
  }

  // --- Close all files serially ---
  for (int i = 0; i < tot_trajs; ++i) {
    nc_close(ncid_lat[i]);
    nc_close(ncid_lon[i]);
    nc_close(ncid_key[i]);
  }
}

// MPI-aware function to read a NetCDF float variable into memory
void read_nc_day_into_par(int ncid, const std::string& varname,
                          float* out_buffer, size_t block_size) {
  int varid;
  int retval = nc_inq_varid(ncid, varname.c_str(), &varid);
  if (retval) {
    std::cerr << "Error getting varid for " << varname << "\n";
    MPI_Abort(MPI_COMM_WORLD, retval);
  }

  // Example: read the full variable along first dimension (adjust if needed)
  size_t start[1] = {0};
  size_t count[1] = {block_size};

  retval = nc_get_vara_float(ncid, varid, start, count, out_buffer);
  if (retval) {
    std::cerr << "Error reading variable " << varname << "\n";
    MPI_Abort(MPI_COMM_WORLD, retval);
  }
}

// ---------------------------------------------------------------------------
// MPI-aware function to read a NetCDF int variable into memory
void read_nc_day_i_into_par(int ncid, const std::string& varname,
                            int* out_buffer, size_t block_size) {
  int varid;
  int retval = nc_inq_varid(ncid, varname.c_str(), &varid);
  if (retval) {
    std::cerr << "Error getting varid for " << varname << "\n";
    MPI_Abort(MPI_COMM_WORLD, retval);
  }

  size_t start[1] = {0};
  size_t count[1] = {block_size};

  retval = nc_get_vara_int(ncid, varid, start, count, out_buffer);
  if (retval) {
    std::cerr << "Error reading variable " << varname << "\n";
    MPI_Abort(MPI_COMM_WORLD, retval);
  }
}

void load_trajectories_parallel_mpi(int tot_trajs, size_t block_size,
                                    const std::string& field,
                                    const std::string& N_traj,
                                    const std::string& t, const std::string& ny,
                                    std::vector<float>& lat_traj,
                                    std::vector<float>& lon_traj,
                                    std::vector<int>& ke_traj, MPI_Comm comm) {
  int rank, nprocs;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nprocs);

  // Allocate full array (all ranks can have it, or only rank 0 if memory is
  // tight)
  lat_traj.resize(tot_trajs * block_size);
  lon_traj.resize(tot_trajs * block_size);
  ke_traj.resize(tot_trajs * block_size);

  // Determine the slice for this rank
  int start = (tot_trajs * rank) / nprocs;
  int end = (tot_trajs * (rank + 1)) / nprocs;

  for (int i = start; i < end; ++i) {
    std::string set = std::to_string(i);
    size_t offset = i * block_size;  // direct offset in global array

    // Build filenames
    std::string lat_file =
        "/home/pfremont/scratch/model_double_gyre/Trajectories/trajectories" +
        field + "_" + N_traj + "_set" + set + "/double_gyre" + field +
        "_lat_set" + set + "_" + ny + "_" + N_traj + "_" + t + ".nc";
    std::string lon_file =
        "/home/pfremont/scratch/model_double_gyre/Trajectories/trajectories" +
        field + "_" + N_traj + "_set" + set + "/double_gyre" + field +
        "_lon_set" + set + "_" + ny + "_" + N_traj + "_" + t + ".nc";
    std::string key_file =
        "/home/pfremont/scratch/model_double_gyre/Trajectories/trajectories" +
        field + "_" + N_traj + "_set" + set + "/double_gyre" + field +
        "_key_set" + set + "_" + ny + "_" + N_traj + "_" + t + ".nc";
    int ncid_lat, ncid_lon, ncid_key;
    int retval;

    // Open NetCDF

    // Open lat file
    retval = nc_open(lat_file.c_str(), NC_NOWRITE, &ncid_lat);
    if (retval != NC_NOERR) {
      std::cerr << "Rank " << rank
                << " Error opening NetCDF lat file: " << nc_strerror(retval)
                << std::endl;
      MPI_Abort(comm, retval);
    }

    // Open lon file
    retval = nc_open(lon_file.c_str(), NC_NOWRITE, &ncid_lon);
    if (retval != NC_NOERR) {
      std::cerr << "Rank " << rank
                << " Error opening NetCDF lon file: " << nc_strerror(retval)
                << std::endl;
      MPI_Abort(comm, retval);
    }

    // Open key file
    retval = nc_open(key_file.c_str(), NC_NOWRITE, &ncid_key);
    if (retval != NC_NOERR) {
      std::cerr << "Rank " << rank
                << " Error opening NetCDF key file: " << nc_strerror(retval)
                << std::endl;
      MPI_Abort(comm, retval);
    }

    // Read directly into the global array at correct offset
    read_nc_day_into_par(ncid_lat, "lat", lat_traj.data() + offset, block_size);
    read_nc_day_into_par(ncid_lon, "lon", lon_traj.data() + offset, block_size);
    read_nc_day_i_into_par(ncid_key, "key", ke_traj.data() + offset,
                           block_size);

    nc_close(ncid_lat);
    nc_close(ncid_lon);
    nc_close(ncid_key);
  }
}

auto Qn_diatom(double V) {
  double Qn = pow(10, -0.541 + 0.811 * log10(V));
  Qn = Qn * pow(10, -6);
  Qn = Qn / 12;
  Qn = Qn * 16 / 106;
  return Qn;
}

auto Qn_euk(double V) {
  double Qn = pow(10, -0.665 + 0.939 * log10(V));
  Qn = Qn * pow(10, -6);
  Qn = Qn / 12;
  Qn = Qn * 16 / 106;
  return Qn;
}

auto Qn_cyano(double V) {
  double Qn = 470 * V;
  Qn = Qn * pow(10, -9);
  Qn = Qn / 12;
  Qn = Qn * 16 / 106;
  return Qn;
}

auto construct_P_mat_vec(int lenlat, int lenlon, vec_i& ke_vec, vec& B_vec,
                         vec& Z_vec, vec& chl_vec, double step) {
  int size_vec = lenlat * lenlon;
  vec P_mat_v(size_vec, 0);
  vec Z_mat_v(size_vec, 0);
  vec chl_mat_v(size_vec, 0);
  vec_i NP_mat_v(size_vec, 0);
  int n_part = B_vec.size();
  double mid_step = step / 2;
  for (int j = 0; j < n_part; ++j) {
    int indo = ke_vec[j];
    P_mat_v[indo] += B_vec[j];
    Z_mat_v[indo] += Z_vec[j];
    NP_mat_v[indo] += 1;
    chl_mat_v[indo] += chl_vec[j];
  }
  struct output_P_mat {
    vec P_mat_v;
    vec Z_mat_v;
    vec_i NP_mat_v;
    vec chl_mat_v;
  };
  return output_P_mat{P_mat_v, Z_mat_v, NP_mat_v, chl_mat_v};
}

auto construct_env_vecs(
    int t, int n_species_tot, int lenlat1, int lenlon1, vec_i& ke_vec,
    vec_i& sp_id_vec, vec& lat_vec, vec& lon_vec, vec& B_vec, vec& chl_vec,
    double step, double step0, double step1, vec& P_mat_v, vec& Z_mat_v,
    vec& CHL_mat_vec, vec_i& NP_mat_v, vec& Nut_vec, vec& Temp_vec,
    vec& Rad_vec, vec& SSD_vec, vec& MLD_vec,
    robin_hood::unordered_map<int, vec>& species_map,
    robin_hood::unordered_map<int, vec>& species_map_chl,
    robin_hood::unordered_map<int, vec>& follow_B_species,
    robin_hood::unordered_map<int, vec>& follow_B_species_s,
    robin_hood::unordered_map<int, vec>& follow_B_species_n,
    robin_hood::unordered_map<int, robin_hood::unordered_map<int, vec>>&
        follow_B_species_transects,
    robin_hood::unordered_set<int> indexes_transects_set,
    robin_hood::unordered_map<int, int>& transects_mapping, vec& follow_B,
    vec& Zo_vec, vec& follow_Z, vec& follow_Z_n, vec& follow_Z_s,
    robin_hood::unordered_map<int, robin_hood::unordered_map<int, vec>>&
        follow_Z_transects) {
  int n_B = B_vec.size();
  vector<double> P_vec(n_B, 0);
  vector<double> N_vec(n_B, 0);
  vector<double> NK_vec(n_B, 0);
  vector<double> T_vec(n_B, 0);
  vector<double> R_vec(n_B, 0);
  vector<double> S_vec(n_B, 0);
  vector<double> M_vec(n_B, 0);
  vector<double> Z_vec(n_B, 0);
  vector<double> chl_t_vec(n_B, 0);
  double sum_NK = 0.0;
  double sum_N = 0.0;
  double abs_zero = 273.15;
  double mid_step = step1 / 2;
  for (int i = 0; i < n_B; ++i) {
    double B_mass = B_vec[i];
    double chl_mass = chl_vec[i];
    double Z_mass = Zo_vec[i];
    int ke = ke_vec[i];
    double lt = lat_vec[i];
    double lo = lon_vec[i];
    P_vec[i] = P_mat_v[ke];
    Z_vec[i] = Z_mat_v[ke];
    chl_t_vec[i] = CHL_mat_vec[ke];
    N_vec[i] = Nut_vec[ke];
    T_vec[i] = Temp_vec[ke] + abs_zero;
    R_vec[i] = Rad_vec[ke];
    S_vec[i] = SSD_vec[ke];
    M_vec[i] = MLD_vec[ke];

    int indexo = sp_id_vec[i];
    if (!isnan(B_mass)) {
      auto& species_map_entry = species_map[indexo];
      species_map_entry[ke] += B_mass;

      auto& follow_B_species_entry = follow_B_species[indexo];
      follow_B_species_entry[t] += B_mass;

      // Reference to avoid repeated lookups
      auto& follow_B_species_n_t = follow_B_species_n[indexo][t];
      auto& follow_Z_n_t = follow_Z_n[t];
      auto& follow_B_species_s_t = follow_B_species_s[indexo][t];
      auto& follow_Z_s_t = follow_Z_s[t];

      if (lt > 5.8 * pow(10.0, 6) / 2) {
        follow_B_species_n_t += B_mass;
        follow_Z_n_t += Z_mass;
      } else {
        follow_B_species_s_t += B_mass;
        follow_Z_s_t += Z_mass;
      }
      if (indexes_transects_set.contains(ke)) {
        int id_tr = transects_mapping[ke];

        auto& follow_B_species_transects_id_tr =
            follow_B_species_transects[id_tr][indexo][t];
        auto& follow_Z_transects_id_tr = follow_Z_transects[id_tr][0][t];

        follow_B_species_transects_id_tr += B_mass;
        follow_Z_transects_id_tr += Z_mass;
      }
      follow_B[t] += B_mass;
      follow_Z[t] += Z_mass;
    }

    if (!isnan(chl_mass)) {
      auto& species_map_entry_chl = species_map_chl[indexo];
      species_map_entry_chl[ke] += chl_mass;
    } else {
      cout << "nanchl" << endl;
    }

    sum_N += N_vec[i];

    double NK = Nut_vec[ke];

    NK_vec[i] = NK;
    sum_NK += NK;
  }
  struct output_env {
    vector<double> P_vec;
    vector<double> Z_vec;
    vector<double> chl_t_vec;
    vector<double> N_vec;
    vector<double> T_vec;
    vector<double> Rad_vec;
    vector<double> R_vec;
    vector<double> S_vec;
    vector<double> M_vec;
    vector<double> NK_vec;
    double sum_NK;
    double sum_N;
  };
  return output_env{P_vec, Z_vec, chl_t_vec, N_vec,  T_vec,  Rad_vec,
                    R_vec, S_vec, M_vec,     NK_vec, sum_NK, sum_N};
}

auto find_control_mus(vec_i& ip, vec_i& ke_vec, vec& mu_max_vec, vec& T_deps,
                      vec& L_deps, vec& N_deps, vec& Nc_deps, vec& To_vec) {
  robin_hood::unordered_map<int, double> control_mus;
  robin_hood::unordered_map<int, double> control_Ncs;
  robin_hood::unordered_map<int, double> control_Ts;
  robin_hood::unordered_map<int, double> control_Tsm;
  int le = mu_max_vec.size();
  robin_hood::unordered_map<int, vec> control_mus0;
  robin_hood::unordered_map<int, vec> control_Ncs0;
  robin_hood::unordered_map<int, vec> control_Ts0;
  for (int k = 0; k < le; ++k) {
    control_mus0[ke_vec[k]].push_back(mu_max_vec[k] * T_deps[k] * L_deps[k] *
                                      N_deps[k]);
    control_Ncs0[ke_vec[k]].push_back(Nc_deps[k]);
    control_Ts0[ke_vec[k]].push_back(To_vec[k]);
  }
  for (auto ki : ip) {
    if (control_mus0.find(ki) != control_mus0.end()) {
      auto& mus_vec = control_mus0[ki];
      auto max_it = std::max_element(mus_vec.begin(), mus_vec.end());
      double mx = *max_it;
      int indice = std::distance(mus_vec.begin(), max_it);
      double Nc_cont = control_Ncs0[ki][indice];
      control_mus[ki] = mx;
      control_Ncs[ki] = Nc_cont;
    }
  }
  struct outputs {
    robin_hood::unordered_map<int, double> control_mus;
    robin_hood::unordered_map<int, double> control_Ncs;
  };
  return outputs{control_mus, control_Ncs};
}

struct output_growth {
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
};

output_growth growth(
    int& t, int lenlo0, int lenlt0, int step_phy, vec_i ke_unique,
    double& n_species_tot, int& n_B, int& L_lim, int& SS_lim, double tauT,
    double AT, double TN, double BT, double bT, double d, double g, double c_z,
    double d_z, double d_z2, double kz, double Kc, double e_w, double e_p,
    double theta_max, double dt_bio, double const thresh_dup,
    double const thresh_death, vec& T_vec, vec& To_vec, vec& NK_vec, vec& S_vec,
    vec& M_vec, vec& R_vec, vec_i& sp_id_vec, vec& mu_max_vec, vec& alpha_all,
    vec& P_vec, vec& Z_vec, vec& Zo_vec, vec& chl_t_vec, vec& Nc_vec,
    vec& N_vec, vec& B_vec, vec& chl_vec, vec& lt_vec, vec& lo_vec,
    vec_i& p_id_vec, vec_i& ke_vec, vec_i& NP_mat_vec, int Trsprt, int CC,
    double step0, string GT, double volume_reference, vec Qns_all) {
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
  vec_i i_reps;
  vec_i ke_rep;

  vec L_deps;
  vec T_deps;
  vec N_deps;
  robin_hood::unordered_map<int, double> Ztr_dict;
  double mid_step0 = step0 / 2;

  T_deps.reserve(n_B);
  L_deps.reserve(n_B);
  N_deps.reserve(n_B);
  // calculating growth dependencies
  for (int i = 0; i < n_B; ++i) {
    double T_dep = tauT * exp(-AT * (1 / T_vec[i] - 1 / TN)) *
                   exp(-BT * pow(abs(T_vec[i] - To_vec[i]), bT));
    T_deps.push_back(T_dep);
    double L_dep = 1;
    if (L_lim == 1) {
      double tau0 = S_vec[i] / 2;
      double H = M_vec[i];
      double J = R_vec[i];
      double alpha = alpha_all[sp_id_vec[i]];
      double phi = mu_max_vec[i] * tau0 / (alpha * J);
      double k = e_w;
      if (SS_lim == 1) {
        k += e_p * P_vec[i];
      }
      double F1 = F(phi * exp(k * H), tau0);
      double F2 = F(phi, tau0);
      double F3 = F(phi * exp(k * H), 0);
      double F4 = F(phi, 0);
      L_dep =
          L_dep * 2 * (F1 - F2 - F3 + F4) /
          (H * k);  // here in day-1 (the factor 2 reflects rise and fall of the
                    // sun) but the growth rate is later multiplied by dt_bio
      L_deps.push_back(L_dep);
    } else {
      L_deps.push_back(1);
    }
    double N_dep = N_vec[i] / (N_vec[i] + Nc_vec[i]);
    N_deps.push_back(N_dep);
  }
  auto controls = find_control_mus(ke_unique, ke_vec, mu_max_vec, T_deps,
                                   L_deps, N_deps, Nc_vec, To_vec);
  auto control_mus = controls.control_mus;
  auto control_Ncs = controls.control_Ncs;
  std::vector<double> control_mu(n_B);
  std::vector<double> control_Nc(n_B);
  for (size_t i = 0; i < n_B; ++i) {
    control_mu[i] = control_mus[ke_vec[i]];
    control_Nc[i] = control_Ncs[ke_vec[i]];
  }

  // calculate growth rates depending on the growth model
  std::tuple<std::vector<double>, std::vector<double>, std::vector<double>,
             std::vector<double>, std::vector<double>>
      result;
  if (CC == 0) {
    if (GT == "0") {
      result = calculate_gr_GT0_CC0(
          mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec, ke_vec, control_mu,
          T_deps, control_Nc, Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "1") {
      result = calculate_gr_GT1_CC0(
          mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec, ke_vec, control_mu,
          T_deps, control_Nc, Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "2") {
      result =
          calculate_gr_GT2_CC0(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "3") {
      result =
          calculate_gr_GT3_CC0(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "4") {
      result =
          calculate_gr_GT4_CC0(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "5") {
      result =
          calculate_gr_GT5_CC0(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    }
  } else if (CC == 1) {
    if (GT == "0") {
      result = calculate_gr_GT0_CC1(
          mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec, ke_vec, control_mu,
          T_deps, control_Nc, Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "1") {
      result = calculate_gr_GT1_CC1(
          mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec, ke_vec, control_mu,
          T_deps, control_Nc, Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "2") {
      result =
          calculate_gr_GT2_CC1(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "3") {
      result =
          calculate_gr_GT3_CC1(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "4") {
      result =
          calculate_gr_GT4_CC1(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    } else if (GT == "5") {
      result =
          calculate_gr_GT5_CC1(mu_max_vec, T_vec, L_deps, N_deps, P_vec, NK_vec,
                               ke_vec, control_mu, T_deps, Z_vec, control_Nc,
                               Kc, d, g, c_z, d_z, d_z2, kz, tauT, AT, TN);
    }
  }

  // Extract GR and GR_z from the tuple result
  vec GRs = std::get<0>(result);  // GR vector
  vec GR_zs = std::get<1>(result);
  vec GR_chls = std::get<2>(result);
  vec D_chls = std::get<3>(result);
  vec D_zoops = std::get<4>(result);

  // final loop for update biomass vec and create reproduction and deaths
  // vectors
  for (int i = 0; i < n_B; ++i) {
    double spid = sp_id_vec[i];
    int spid_ind = int(spid);
    double Qn = Qns_all[spid_ind];
    double P = P_vec[i];
    double B = B_vec[i];
    double D_zoo = D_zoops[i];
    double GR = GRs[i];
    if (P > 0) {
      B_vec[i] += B * GR * dt_bio - D_zoo * dt_bio * B / P;
    } else {
      B_vec[i] += B * GR * dt_bio;
    }
    if (L_lim == 1) {
      double alpha = alpha_all[sp_id_vec[i]];
      double J = R_vec[i];
      double t_dep = T_deps[i];
      double Pc = GR_chls[i];                     // carbon prod (in d-1)
      double C = B_vec[i] * (106 / 16) * 12.011;  // carbon of part i
      double chl = chl_vec[i];
      double theta = chl / C;
      // double kcl=theta_max; // consider max chl prod
      double rho_chl =
          (theta_max * theta_max * Pc) /
          (alpha * J * theta);  // ratio of chl a synthesis to carbon fixation.
      if (isnan(rho_chl) || isinf(rho_chl)) {
        rho_chl = 0;
      }
      double D_chl = D_chls[i];
      chl_vec[i] += (C * Pc * rho_chl - D_chl * chl) * dt_bio;
      double C_T = P * ((106 / 16) * 12.011);
      double D_zoo_C = D_zoo * ((106 / 16) * 12.011);
      chl_vec[i] -=
          D_zoo_C * (chl / C_T) * dt_bio;  // (C/C_T)*(chl/C) simplified
    } else {
      double t_dep = T_deps[i];
      double Pc = GR_chls[i];
      double C = B_vec[i] * (106 / 16) * 12.011;
      chl_vec[i] += (C * Pc * theta_max - D_chls[i] * chl_vec[i]) * dt_bio;
      double chl = chl_vec[i];
      double C_T = P * ((106 / 16) * 12.011);
      double D_zoo_C = D_zoo * ((106 / 16) * 12.011);
      chl_vec[i] -= D_zoo_C * (chl / C_T) * dt_bio;
    }

    if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
      Zo_vec[i] += Zo_vec[i] * GR_zs[i] * dt_bio;
      if (Zo_vec[i] < 0) {
        Zo_vec[i] = 0;
      }
    }
    if (B_vec[i] >= thresh_dup & !(isnan(B_vec[i])) & Trsprt == 1 &
        t % step_phy == 0) {
      repro_mu.push_back(mu_max_vec[i]);
      repro_Nc.push_back(Nc_vec[i]);
      repro_To.push_back(To_vec[i]);
      repro_B.push_back(B_vec[i] / 2);
      repro_chl.push_back(chl_vec[i] / 2);
      if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
        repro_Z.push_back(Zo_vec[i] / 2);
      }
      repro_sp_id.push_back(spid);
      lt_rep.push_back(lt_vec[i]);
      lo_rep.push_back(lo_vec[i]);
      p_id_rep.push_back(p_id_vec[i]);
      i_reps.push_back(i);
      int ke_name = ke_vec[i];
      ke_rep.push_back(ke_name);
      B_vec[i] = B_vec[i] / 2;

      if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
        Zo_vec[i] = Zo_vec[i] / 2;
      }

      NP_mat_vec[ke_name] += 1;  // one more particle in this grid point
    }

    double tdeath = Qn / volume_reference;
    if (B_vec[i] < tdeath || isnan(B_vec[i]) || isinf(B_vec[i]) ||
        isnan(Zo_vec[i]) || isinf(Zo_vec[i]) || isnan(ke_vec[i]) ||
        isinf(ke_vec[i]) || isnan(chl_vec[i]) || isinf(chl_vec[i])) {
      int ke_name = ke_vec[i];
      deaths.push_back(i);
      if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
        Ztr_dict[ke_name] += Zo_vec[i];
      }

      NP_mat_vec[ke_name] += -1;  // one less particle in this grid point
    }
  }
  return output_growth{repro_mu, repro_sp_id, repro_Nc, repro_B, repro_chl,
                       repro_Z,  repro_To,    deaths,   lt_rep,  lo_rep,
                       p_id_rep, ke_rep,      Ztr_dict};
}

// ---------------------- Parallel growth wrapper ------------------------
output_growth run_parallel_growth(
    int t, vec& B_vec, vec& chl_vec, vec& Zo_vec, vec_i& NP_mat_vec,
    vec& chl_t_vec, vec& T_vec, vec& To_vec, vec& NK_vec, vec& S_vec,
    vec& M_vec, vec& R_vec, vec_i& sp_id_vec, vec& mu_max_vec, vec& alpha_all,
    vec& P_vec, vec& Z_vec, vec& Nc_vec, vec& N_vec, vec& lt_vec, vec& lo_vec,
    vec_i& p_id_vec, vec_i& ke_vec, int lenlt1, int lenlo1, int step_phy,
    const vec_i& ke_unique, double n_species_tot1, int n_B, int L_lim,
    int SS_lim, double tauT, double AT, double TN, double BT, double bT,
    double d, double g, double c_z, double d_z, double d_z2, double kz,
    double Kc, double e_w, double e_p, double theta_max, double dt_bio,
    double thresh_dup, double thresh_death, int Trsprt, int CC, double step0,
    string GT, double volume_reference, vec Qns_all) {
  int nthreads = omp_get_max_threads();
  int ke_min = 0;
  int ke_max = lenlt1 * lenlo1 - 1;
  int range = ke_max - ke_min + 1;
  int chunk = (range + nthreads - 1) / nthreads;

  // ------------------- Precompute KE indices per thread -------------------
  std::vector<std::vector<int>> ke_indices_per_thread(nthreads);
  for (size_t i = 0; i < ke_vec.size(); ++i) {
    int ke = ke_vec[i];
    int tid = (ke - ke_min) / chunk;
    if (tid >= nthreads) tid = nthreads - 1;
    ke_indices_per_thread[tid].push_back(i);
  }

  // ------------------- Thread-local structs -------------------
  struct ThreadData {
    vec T, To, NK, S, M, R;
    vec_i sp_id, p_id, ke, NP_mat, inds;
    vec mu_max, alpha_all;
    vec P, Z, Zo, Nc, N, B, chl_t, chl, lt, lo;
  };

  struct ThreadOutput {
    vec B, chl, Zo;
    vec_i NP_mat;
    output_growth growth_out;
  };

  std::vector<ThreadData> thread_inputs(nthreads);
  std::vector<ThreadOutput> thread_outputs(nthreads);

  // ------------------- Prepare thread-local slices -------------------
  for (int tid = 0; tid < nthreads; ++tid) {
    auto& indices = ke_indices_per_thread[tid];
    auto& in = thread_inputs[tid];

    in.T.reserve(indices.size());
    in.To.reserve(indices.size());
    in.NK.reserve(indices.size());
    in.S.reserve(indices.size());
    in.M.reserve(indices.size());
    in.R.reserve(indices.size());
    in.sp_id.reserve(indices.size());
    in.mu_max.reserve(indices.size());
    // in.alpha_all.reserve(indices.size());
    in.P.reserve(indices.size());
    in.chl_t.reserve(indices.size());
    in.Z.reserve(indices.size());
    in.Zo.reserve(indices.size());
    // in.NP.reserve(indices.size());
    in.Nc.reserve(indices.size());
    in.N.reserve(indices.size());
    in.B.reserve(indices.size());
    in.chl.reserve(indices.size());
    in.lt.reserve(indices.size());
    in.lo.reserve(indices.size());
    in.p_id.reserve(indices.size());
    in.ke.reserve(indices.size());
    in.inds.reserve(indices.size());
    // in.NP_mat.reserve(ke_max);

    for (int idx : indices) {
      in.T.push_back(T_vec[idx]);
      in.To.push_back(To_vec[idx]);
      in.NK.push_back(NK_vec[idx]);
      in.S.push_back(S_vec[idx]);
      in.M.push_back(M_vec[idx]);
      in.R.push_back(R_vec[idx]);
      in.sp_id.push_back(sp_id_vec[idx]);
      in.mu_max.push_back(mu_max_vec[idx]);
      // in.alpha_all.push_back(alpha_all[idx]);
      in.P.push_back(P_vec[idx]);
      in.chl_t.push_back(chl_t_vec[idx]);
      in.Z.push_back(Z_vec[idx]);
      in.Zo.push_back(Zo_vec[idx]);
      // in.NP.push_back(NP_vec[idx]);
      in.Nc.push_back(Nc_vec[idx]);
      in.N.push_back(N_vec[idx]);
      in.B.push_back(B_vec[idx]);
      in.chl.push_back(chl_vec[idx]);
      in.lt.push_back(lt_vec[idx]);
      in.lo.push_back(lo_vec[idx]);
      in.p_id.push_back(p_id_vec[idx]);
      in.ke.push_back(ke_vec[idx]);
      in.inds.push_back(idx);
      // in.NP_mat.push_back(NP_mat_vec[idx]);
    }
    in.NP_mat = vec_i(ke_max + 1, 0);
  }

// ------------------- Parallel growth -------------------
#pragma omp parallel
  {
    int tid = omp_get_thread_num();
    auto& indices = ke_indices_per_thread[tid];
    auto& in = thread_inputs[tid];
    auto& out = thread_outputs[tid];

    out.B.reserve(indices.size());
    out.chl.reserve(indices.size());
    out.Zo.reserve(indices.size());
    // out.NP_mat.reserve();

    vec B_local = in.B;
    vec chl_local = in.chl;
    vec Zo_local = in.Zo;
    vec_i NP_local = in.NP_mat;
    vec_i ke_local = in.ke;
    vec_i inds_locs = in.inds;

    int n_B_loc = ke_local.size();
    auto gvecs = growth(
        t, lenlo1, lenlt1, step_phy, ke_unique, n_species_tot1, n_B_loc, L_lim,
        SS_lim, tauT, AT, TN, BT, bT, d, g, c_z, d_z, d_z2, kz, Kc, e_w, e_p,
        theta_max, dt_bio, thresh_dup, thresh_death, in.T, in.To, in.NK, in.S,
        in.M, in.R, in.sp_id, in.mu_max, alpha_all, in.P, in.Z, Zo_local,
        in.chl_t, in.Nc, in.N, B_local, chl_local, in.lt, in.lo, in.p_id,
        ke_local, NP_local, Trsprt, CC, step0, GT, volume_reference, Qns_all);

    out.B.insert(out.B.end(), B_local.begin(), B_local.end());
    out.chl.insert(out.chl.end(), chl_local.begin(), chl_local.end());
    out.Zo.insert(out.Zo.end(), Zo_local.begin(), Zo_local.end());

    out.NP_mat = NP_local;

    vec_i deaths_local;
    for (int id = 0; id < gvecs.deaths.size(); id++) {
      int ido = gvecs.deaths[id];
      int ok_ind = inds_locs[ido];
      deaths_local.push_back(ok_ind);
    }
    out.growth_out.repro_mu.insert(out.growth_out.repro_mu.end(),
                                   make_move_iterator(gvecs.repro_mu.begin()),
                                   make_move_iterator(gvecs.repro_mu.end()));

    out.growth_out.repro_sp_id.insert(
        out.growth_out.repro_sp_id.end(),
        make_move_iterator(gvecs.repro_sp_id.begin()),
        make_move_iterator(gvecs.repro_sp_id.end()));

    out.growth_out.repro_Nc.insert(out.growth_out.repro_Nc.end(),
                                   make_move_iterator(gvecs.repro_Nc.begin()),
                                   make_move_iterator(gvecs.repro_Nc.end()));

    out.growth_out.repro_B.insert(out.growth_out.repro_B.end(),
                                  make_move_iterator(gvecs.repro_B.begin()),
                                  make_move_iterator(gvecs.repro_B.end()));

    out.growth_out.repro_chl.insert(out.growth_out.repro_chl.end(),
                                    make_move_iterator(gvecs.repro_chl.begin()),
                                    make_move_iterator(gvecs.repro_chl.end()));

    out.growth_out.repro_Z.insert(out.growth_out.repro_Z.end(),
                                  make_move_iterator(gvecs.repro_Z.begin()),
                                  make_move_iterator(gvecs.repro_Z.end()));

    out.growth_out.repro_To.insert(out.growth_out.repro_To.end(),
                                   make_move_iterator(gvecs.repro_To.begin()),
                                   make_move_iterator(gvecs.repro_To.end()));

    out.growth_out.deaths.insert(out.growth_out.deaths.end(),
                                 make_move_iterator(deaths_local.begin()),
                                 make_move_iterator(deaths_local.end()));

    out.growth_out.lt_rep.insert(out.growth_out.lt_rep.end(),
                                 make_move_iterator(gvecs.lt_rep.begin()),
                                 make_move_iterator(gvecs.lt_rep.end()));

    out.growth_out.lo_rep.insert(out.growth_out.lo_rep.end(),
                                 make_move_iterator(gvecs.lo_rep.begin()),
                                 make_move_iterator(gvecs.lo_rep.end()));

    out.growth_out.p_id_rep.insert(out.growth_out.p_id_rep.end(),
                                   make_move_iterator(gvecs.p_id_rep.begin()),
                                   make_move_iterator(gvecs.p_id_rep.end()));

    out.growth_out.ke_rep.insert(out.growth_out.ke_rep.end(),
                                 make_move_iterator(gvecs.ke_rep.begin()),
                                 make_move_iterator(gvecs.ke_rep.end()));

    // Move the map
    out.growth_out.Ztr_dict = move(gvecs.Ztr_dict);

    // ---- Clear gvecs to prevent accidental use ----
    // Clear the entire gvecs struct
    gvecs = output_growth();  // or default constructor
  }
  // cout << "ok4" << endl;
  //  ------------------- Sequential merge of only modified vectors
  //  -------------------
  output_growth merged_output;

  for (int tid = 0; tid < nthreads; ++tid) {
    auto& indices = ke_indices_per_thread[tid];
    auto& out = thread_outputs[tid];
    for (size_t i = 0; i < indices.size(); ++i) {
      int idx = indices[i];
      // cout << idx<< endl;
      if (idx > B_vec.size()) {
        cout << idx << endl;
        cout << "error" << endl;
      }
      B_vec[idx] = out.B[i];
      chl_vec[idx] = out.chl[i];
      Zo_vec[idx] = out.Zo[i];
    }

    for (int k = 0; k < ke_max + 1; ++k) {
      NP_mat_vec[k] += out.NP_mat[k];
    }

    merged_output.repro_mu.insert(
        merged_output.repro_mu.end(),
        std::make_move_iterator(out.growth_out.repro_mu.begin()),
        std::make_move_iterator(out.growth_out.repro_mu.end()));
    merged_output.repro_sp_id.insert(
        merged_output.repro_sp_id.end(),
        std::make_move_iterator(out.growth_out.repro_sp_id.begin()),
        std::make_move_iterator(out.growth_out.repro_sp_id.end()));
    merged_output.repro_Nc.insert(
        merged_output.repro_Nc.end(),
        std::make_move_iterator(out.growth_out.repro_Nc.begin()),
        std::make_move_iterator(out.growth_out.repro_Nc.end()));
    merged_output.repro_B.insert(
        merged_output.repro_B.end(),
        std::make_move_iterator(out.growth_out.repro_B.begin()),
        std::make_move_iterator(out.growth_out.repro_B.end()));
    merged_output.repro_chl.insert(
        merged_output.repro_chl.end(),
        std::make_move_iterator(out.growth_out.repro_chl.begin()),
        std::make_move_iterator(out.growth_out.repro_chl.end()));
    merged_output.repro_Z.insert(
        merged_output.repro_Z.end(),
        std::make_move_iterator(out.growth_out.repro_Z.begin()),
        std::make_move_iterator(out.growth_out.repro_Z.end()));
    merged_output.repro_To.insert(
        merged_output.repro_To.end(),
        std::make_move_iterator(out.growth_out.repro_To.begin()),
        std::make_move_iterator(out.growth_out.repro_To.end()));
    merged_output.deaths.insert(
        merged_output.deaths.end(),
        std::make_move_iterator(out.growth_out.deaths.begin()),
        std::make_move_iterator(out.growth_out.deaths.end()));
    merged_output.lt_rep.insert(
        merged_output.lt_rep.end(),
        std::make_move_iterator(out.growth_out.lt_rep.begin()),
        std::make_move_iterator(out.growth_out.lt_rep.end()));
    merged_output.lo_rep.insert(
        merged_output.lo_rep.end(),
        std::make_move_iterator(out.growth_out.lo_rep.begin()),
        std::make_move_iterator(out.growth_out.lo_rep.end()));
    merged_output.p_id_rep.insert(
        merged_output.p_id_rep.end(),
        std::make_move_iterator(out.growth_out.p_id_rep.begin()),
        std::make_move_iterator(out.growth_out.p_id_rep.end()));
    merged_output.ke_rep.insert(
        merged_output.ke_rep.end(),
        std::make_move_iterator(out.growth_out.ke_rep.begin()),
        std::make_move_iterator(out.growth_out.ke_rep.end()));

    for (const auto& kv : out.growth_out.Ztr_dict) {
      // Use operator[] to safely default initialize if missing
      merged_output.Ztr_dict[kv.first] += kv.second;
    }

    // --- Clear thread-local vectors AFTER merging ---
    out.B.clear();
    out.chl.clear();
    out.Zo.clear();
    out.NP_mat.clear();
    out.growth_out = output_growth();  // reset growth_out for next timestep
  }

  return merged_output;
}

auto reboot_trajectories(int t, int lenlo0, int lenlt0, vec_i& free_keys,
                         vec_i& ke_vec, vec_i& p_id_vec, vec& lt_vec,
                         vec& lo_vec,
                         robin_hood::unordered_map<int, vec_f>& lat_dict,
                         robin_hood::unordered_map<int, vec_f>& lon_dict,
                         robin_hood::unordered_map<int, vec_i>& pid_dict,
                         double step0) {
  int n_part = lt_vec.size();
  vec_i to_rem;
  int count_error0 = 0;
  vec_i failed_reboot;
  vec_i founds;
  int counti = 0;
  int n_found = 0;
  double mid_step0 = step0 / 2;
  for (int i = 0; i < n_part; ++i) {
    int ke = ke_vec[i];
    double ltr = lt_vec[i];
    double lor = lo_vec[i];
    vec_f latits0 = lat_dict[ke];
    vec_f longis0 = lon_dict[ke];
    vec_i ind_vec = pid_dict[ke];
    int N_free = latits0.size();
    int found = 0;
    int fk = -1;
    double index = -1.0;
    for (int j = 0; j < N_free; ++j) {
      double lts = latits0[j];
      double los = longis0[j];
      double dlt = abs(ltr - lts);
      double dlo = abs(lor - los);
      // not very precise but to go fast
      if ((dlt < 60000) & (dlo < 60000)) {
        fk = j;
        break;
      }
    }
    if (fk == -1 & N_free > 0) {
      fk = 0;
    }
    if (N_free > 0 && fk != -1) {
      int n_pid = free_keys[ind_vec[fk]];
      found++;
      n_found++;
      lt_vec[i] = latits0[fk];
      lo_vec[i] = longis0[fk];
      p_id_vec[i] = n_pid;
      to_rem.push_back(n_pid);
      lat_dict[ke].erase(lat_dict[ke].begin() + fk);
      lon_dict[ke].erase(lon_dict[ke].begin() + fk);
      pid_dict[ke].erase(pid_dict[ke].begin() + fk);
    } else {
      count_error0++;
      failed_reboot.push_back(i);
    }
  }
  unordered_set<int> to_remove(to_rem.begin(), to_rem.end());
  free_keys.erase(remove_if(free_keys.begin(), free_keys.end(),
                            [&](int k) { return to_remove.count(k); }),
                  free_keys.end());

  return failed_reboot;
}

std::vector<int> reboot_trajectories_parallel(
    int t, int lenlo0, int lenlt0, vec_i& free_keys, vec_i& ke_vec,
    vec_i& p_id_vec, vec& lt_vec, vec& lo_vec,
    robin_hood::unordered_map<int, vec_f>& lat_dict,
    robin_hood::unordered_map<int, vec_f>& lon_dict,
    robin_hood::unordered_map<int, vec_i>& pid_dict,
    robin_hood::unordered_map<int, vec_i>& follow_part_pid,
    robin_hood::unordered_map<int, int>& follow_part_current_pid,
    robin_hood::unordered_set<int>& tracked_pids, vec_i& p_id_rep,
    double step0) {
  int tot_xx = lenlo0 * lenlt0;
  int n_part = lt_vec.size();
  int nthreads = omp_get_max_threads();
  // --- Precompute particle indices per thread based on ke_vec ---
  std::vector<std::vector<int>> ke_vec_local(nthreads);
  for (int i = 0; i < n_part; ++i) {
    int ke = ke_vec[i];
    int tid = ke * nthreads / tot_xx;  // partition keys
    if (tid >= nthreads) tid = nthreads - 1;
    ke_vec_local[tid].push_back(i);
  }
  // --- Thread-local dictionaries ---
  std::vector<robin_hood::unordered_map<int, vec_f>> lat_thread(nthreads);
  std::vector<robin_hood::unordered_map<int, vec_f>> lon_thread(nthreads);
  std::vector<robin_hood::unordered_map<int, vec_i>> pid_thread(nthreads);

  std::vector<std::vector<std::pair<int, int>>> thread_follow_updates(nthreads);

  std::vector<std::vector<int>> thread_failed(nthreads);
  std::vector<std::vector<int>> thread_to_rem(nthreads);

  robin_hood::unordered_map<int, int> pid_to_ide;
  pid_to_ide.reserve(follow_part_current_pid.size());
  for (const auto& [ide, pid] : follow_part_current_pid) {
    auto res = pid_to_ide.find(pid);
    if (res != pid_to_ide.end()) {
      cout << "COLLISION at pid=" << pid << " claimed by ide=" << res->second
           << " and ide=" << ide << endl;
    }
    pid_to_ide[pid] = ide;
  }

  robin_hood::unordered_map<int, int> pid_to_ide_rep;
  pid_to_ide_rep.reserve(p_id_rep.size());
  for (int j = 0; j < p_id_rep.size(); ++j) {
    pid_to_ide_rep[p_id_rep[j]] = j;
  }
// --- Parallel processing ---
#pragma omp parallel
  {
    int tid = omp_get_thread_num();
    auto& indices = ke_vec_local[tid];
    auto& failed_local = thread_failed[tid];
    auto& to_rem_local = thread_to_rem[tid];
    auto& lat_local = lat_thread[tid];
    auto& lon_local = lon_thread[tid];
    auto& pid_local = pid_thread[tid];

    for (int i : indices) {
      int ke = ke_vec[i];
      double ltr = lt_vec[i];
      double lor = lo_vec[i];

      // Copy vector to thread-local if not already done
      if (lat_local.find(ke) == lat_local.end() &&
          lat_dict.find(ke) != lat_dict.end()) {
        lat_local[ke] = lat_dict[ke];
        lon_local[ke] = lon_dict[ke];
        pid_local[ke] = pid_dict[ke];
      }

      auto& latits0 = lat_local[ke];
      auto& longis0 = lon_local[ke];
      auto& ind_vec = pid_local[ke];
      int N_free = latits0.size();
      int fk = -1;
      // take the last trajectory in the grid point
      if (N_free > 0) {
        fk = N_free - 1;
        int n_pid = free_keys[ind_vec[fk]];
        lt_vec[i] = latits0[fk];
        lo_vec[i] = longis0[fk];
        int old_pid = p_id_vec[i];
        p_id_vec[i] = n_pid;
        to_rem_local.push_back(n_pid);

        auto it = pid_to_ide.find(old_pid);

        if (it != pid_to_ide.end()) {
          thread_follow_updates[tid].push_back({it->second, n_pid});
        }

        auto ito = pid_to_ide_rep.find(old_pid);
        if (ito != pid_to_ide_rep.end()) {
          int ide = ito->second;
          p_id_rep[ide] = n_pid;
        }
        // Swap-and-pop for O(1) removal
        latits0.pop_back();
        longis0.pop_back();
        ind_vec.pop_back();
      } else {
        failed_local.push_back(i);
      }
    }
  }  // end parallel
  // --- Merge thread-local dictionaries into global dict serially ---
  for (int t = 0; t < nthreads; ++t) {
    for (auto& [k, v] : lat_thread[t]) lat_dict[k] = std::move(v);
    for (auto& [k, v] : lon_thread[t]) lon_dict[k] = std::move(v);
    for (auto& [k, v] : pid_thread[t]) pid_dict[k] = std::move(v);
  }

  for (auto& tv : thread_follow_updates) {
    for (auto& [ide, n_pid] : tv) {
      auto& fpp = follow_part_pid.at(ide);
      if (fpp.empty()) {
        cout << "ERROR1: follow_part_pid empty for ide=" << ide
             << " n_pid=" << n_pid << endl;
        continue;
      }
      int old_pid = follow_part_current_pid.at(ide);
      int leno = fpp.size() - 1;
      follow_part_current_pid.at(ide) = n_pid;
      fpp[leno] = n_pid;
      tracked_pids.erase(old_pid);  // <-- retire old
      tracked_pids.insert(n_pid);
    }
  }
  // --- Serial removal from free_keys ---
  std::vector<int> all_to_rem;
  for (const auto& tvec : thread_to_rem)
    all_to_rem.insert(all_to_rem.end(), tvec.begin(), tvec.end());

  unordered_set<int> to_remove(all_to_rem.begin(), all_to_rem.end());
  free_keys.erase(remove_if(free_keys.begin(), free_keys.end(),
                            [&](int k) { return to_remove.count(k); }),
                  free_keys.end());
  // --- Merge failed particles ---
  std::vector<int> failed_reboot_global;
  for (const auto& tf : thread_failed)
    failed_reboot_global.insert(failed_reboot_global.end(), tf.begin(),
                                tf.end());
  return failed_reboot_global;
}

auto find_reproduction_pos(int kea, double ltr, double lor, vec_f& latits,
                           vec_f& longis, vec_i& index_vec) {
  int fk = -1;
  int N_free = latits.size();
  for (int j = 0; j < N_free; ++j) {
    float lts = latits[j];
    float los = longis[j];
    double dlt = abs(ltr - lts);
    double dlo = abs(lor - los);
    if ((dlt < 60000) & (dlo < 60000)) {
      fk = j;
      break;
    }
  }
  int found = 0;
  int index = -1;
  double disto0 = 1000000000000000.0;
  if (fk == -1 & N_free > 0) {
    // assigning to the closest available traj
    for (int j = 0; j < N_free; ++j) {
      double lts = latits[j];
      double los = longis[j];
      double disto = pow(ltr - lts, 2.0) + pow(lor - los, 2.0);
      if (disto < disto0) {
        disto0 = disto;
        fk = j;
        // found++;
      }
    }
    if (fk > -1 & fk < N_free) {
      found++;
      disto0 = sqrt(pow(ltr - latits[fk], 2.0) + pow(lor - longis[fk], 2.0));
      if (disto0 > 1e6) {
        cout << "dist" << endl;
        cout << ltr << endl;
        cout << lor << endl;
        cout << kea << endl;
        cout << "" << endl;
        for (int j = 0; j < 5; ++j) {
          cout << latits[j] << endl;
          cout << longis[j] << endl;
          cout << "" << endl;
        }
      }
    } else {
      cout << "ERROR find pos" << '\n';
    }
  } else if (fk != -1 & N_free > 0) {
    index = index_vec[fk];
  }
  int found0 = 0;
  if (found == 0 & fk == -1) {
    found0++;
  }
  struct result {
    int ind;
    int ind0;
    int ind1;
    double disto0;
    int ind2;
  };
  return result{fk, index, found, disto0, found0};
}

auto reproduction(int N_repro, robin_hood::unordered_map<int, vec_f>& lat_dict,
                  robin_hood::unordered_map<int, vec_f>& lon_dict,
                  robin_hood::unordered_map<int, vec_i>& pid_dict, vec& lt_rep,
                  vec& lo_rep, vec_i& ke_rep, vec_i& p_id_rep, vec_i& free_keys,
                  const int n_trajs_tot) {
  vec repro_lt;
  vec repro_lo;
  int count_error = 0;
  // int count_error0=0;
  vec_i repro_p_id_parents;
  vec_i repro_p_id_child;
  vec_i to_remove;
  vec_i failed_repros;
  // vec distances;
  for (int i = 0; i < N_repro; ++i) {
    int key = ke_rep[i];
    double ltr = lt_rep[i];
    double lor = lo_rep[i];

    vec_f latits0 = lat_dict[key];
    vec_f longis0 = lon_dict[key];
    vec_i ind_vec = pid_dict[key];
    int N_free = latits0.size();
    int fk = -1;
    int fk1 = -1;
    if (N_free > 0) {
      fk = N_free - 1;
      fk1 = ind_vec[fk];
    }

    if (fk == -1) {
      cout << fk1 << endl;
      count_error++;
      failed_repros.push_back(i);
      repro_lt.push_back(0);
      repro_lo.push_back(0);
      repro_p_id_parents.push_back(0);
      repro_p_id_child.push_back(0);
    } else {
      repro_p_id_parents.push_back(p_id_rep[i]);
      repro_p_id_child.push_back(free_keys[fk1]);
      double laa = latits0[fk];
      double loo = longis0[fk];
      int child_pid = free_keys[fk1];

      if (std::abs(latits0[fk] - ltr) > 100000) {
        cout << "BAD REPRO MAPPING" << " key=" << key << " fk=" << fk
             << " fk1=" << fk1 << " child_pid=" << child_pid
             << " repro_lt=" << latits0[fk] << " lt_re=" << ltr
             << " repro_lo=" << longis0[fk] << " lon_traj=" << lor << endl;
      }
      repro_lt.push_back(laa);
      repro_lo.push_back(loo);
      to_remove.push_back(fk1);

      lat_dict[key].pop_back();
      lon_dict[key].pop_back();
      pid_dict[key].pop_back();
    }
  }

  struct output_reproduction {
    vec_i failed_repros;
    vec_i to_remove;
    vec repro_lt;
    vec repro_lo;
    vec_i repro_p_id_parents;
    vec_i repro_p_id_child;
    int count_error;
  };
  return output_reproduction{
      failed_repros,      to_remove,        repro_lt,   repro_lo,
      repro_p_id_parents, repro_p_id_child, count_error};
}

void deaths_update(vec_i& deaths, vec_i& free_keys, vec& mu_max_vec, vec& B_vec,
                   vec& chl_vec, vec& Nc_vec, vec_i& p_id_vec, vec_i& sp_id_vec,
                   vec& lt_vec, vec& lo_vec, vec& To_vec, vec& Zo_vec,
                   vec_i& ke_vec, string GT) {
  int c = 0;
  int ndeaths = deaths.size();
  int n_free = free_keys.size();
  int ok_n = n_free + ndeaths;
  for (int i = ndeaths - 1; i >= 0; i--) {
    int id = deaths[i];
    free_keys.push_back(p_id_vec[id]);
    mu_max_vec[id] = mu_max_vec.back();
    mu_max_vec.pop_back();

    Nc_vec[id] = Nc_vec.back();
    Nc_vec.pop_back();

    B_vec[id] = B_vec.back();
    B_vec.pop_back();

    chl_vec[id] = chl_vec.back();
    chl_vec.pop_back();

    p_id_vec[id] = p_id_vec.back();
    p_id_vec.pop_back();

    sp_id_vec[id] = sp_id_vec.back();
    sp_id_vec.pop_back();

    lt_vec[id] = lt_vec.back();
    lt_vec.pop_back();

    lo_vec[id] = lo_vec.back();
    lo_vec.pop_back();

    To_vec[id] = To_vec.back();
    To_vec.pop_back();

    ke_vec[id] = ke_vec.back();
    ke_vec.pop_back();
    if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
      Zo_vec[id] = Zo_vec.back();
      Zo_vec.pop_back();
    }
    c++;
  }
  if (free_keys.size() != ok_n) {
    cout << "check fail" << endl;
  }
}

void reboot_fail_update(vec_i& reboot_fail, vec& mu_max_vec, vec& B_vec,
                        vec& chl_vec, vec& Nc_vec, vec_i& p_id_vec,
                        vec_i& sp_id_vec, vec& lt_vec, vec& lo_vec, vec& To_vec,
                        vec& P_vec, vec& N_vec, vec& NK_vec, vec& T_vec,
                        vec& R_vec, vec& S_vec, vec& M_vec, vec_i& ke_vec,
                        vec& Zo_vec, string GT) {
  int nfail = reboot_fail.size();
  for (int j = nfail - 1; j >= 0; j--) {
    int i = reboot_fail[j];
    mu_max_vec[i] = mu_max_vec.back();
    mu_max_vec.pop_back();

    Nc_vec[i] = Nc_vec.back();
    Nc_vec.pop_back();

    B_vec[i] = B_vec.back();
    B_vec.pop_back();

    chl_vec[i] = chl_vec.back();
    chl_vec.pop_back();

    p_id_vec[i] = p_id_vec.back();
    p_id_vec.pop_back();

    sp_id_vec[i] = sp_id_vec.back();
    sp_id_vec.pop_back();

    lt_vec[i] = lt_vec.back();
    lt_vec.pop_back();

    lo_vec[i] = lo_vec.back();
    lo_vec.pop_back();

    To_vec[i] = To_vec.back();
    To_vec.pop_back();

    P_vec[i] = P_vec.back();
    P_vec.pop_back();

    N_vec[i] = N_vec.back();
    N_vec.pop_back();

    NK_vec[i] = NK_vec.back();
    NK_vec.pop_back();

    T_vec[i] = T_vec.back();
    T_vec.pop_back();

    R_vec[i] = R_vec.back();
    R_vec.pop_back();

    S_vec[i] = S_vec.back();
    S_vec.pop_back();

    M_vec[i] = M_vec.back();
    M_vec.pop_back();

    ke_vec[i] = ke_vec.back();
    ke_vec.pop_back();
    if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
      Zo_vec[i] = Zo_vec.back();
      Zo_vec.pop_back();
    }
  }
}

int reproduction_update(vec_i& failed_repros, vec_i& free_keys, vec& mu_max_vec,
                        vec& B_vec, vec& chl_vec, vec& Zo_vec, vec_i& ke_vec,
                        vec& Nc_vec, vec_i& p_id_vec, vec_i& sp_id_vec,
                        vec& lt_vec, vec& lo_vec, vec& To_vec, vec_i deaths,
                        vec& repro_mu, vec& repro_Nc, vec& repro_B,
                        vec& repro_chl, vec& repro_Zo, vec_i& repro_p_id_child,
                        vec_i& repro_p_id_parents, vec_i& repro_sp_id,
                        vec& repro_lt, vec& repro_lo, vec& lt_rep, vec& lo_rep,
                        vec& repro_To, vec_i& ke_rep, vec_i& to_remove,
                        string GT) {
  sort(begin(to_remove), end(to_remove));
  int k1 = to_remove.size();
  int k2 = free_keys.size();
  int ok_n = k1 - k2;

  for (int k = k1 - 1; k >= 0; k--) {
    free_keys[to_remove[k]] = free_keys.back();
    free_keys.pop_back();
  }
  int nfail = failed_repros.size();
  for (int ku = nfail - 1; ku >= 0; ku--) {
    int i = failed_repros[ku];
    repro_B[i] = repro_B.back();
    repro_B.pop_back();

    repro_chl[i] = repro_chl.back();
    repro_chl.pop_back();

    repro_mu[i] = repro_mu.back();
    repro_mu.pop_back();

    repro_Nc[i] = repro_Nc.back();
    repro_Nc.pop_back();

    repro_To[i] = repro_To.back();
    repro_To.pop_back();

    ke_rep[i] = ke_rep.back();
    ke_rep.pop_back();

    repro_sp_id[i] = repro_sp_id.back();
    repro_sp_id.pop_back();
    if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
      repro_Zo[i] = repro_Zo.back();
      repro_Zo.pop_back();
    }

    repro_lt[i] = repro_lt.back();
    repro_lt.pop_back();

    repro_lo[i] = repro_lo.back();
    repro_lo.pop_back();

    repro_p_id_parents[i] = repro_p_id_parents.back();
    repro_p_id_parents.pop_back();

    repro_p_id_child[i] = repro_p_id_child.back();
    repro_p_id_child.pop_back();

    lt_rep[i] = lt_rep.back();
    lt_rep.pop_back();

    lo_rep[i] = lo_rep.back();
    lo_rep.pop_back();
  }
  int nf = free_keys.size();
  int c = 0;
  int ndeaths = deaths.size();
  int ok_n1 = nf + ndeaths;
  for (int i = ndeaths - 1; i >= 0; i--) {
    int id = deaths[i];
    free_keys.push_back(p_id_vec[id]);
    mu_max_vec[id] = mu_max_vec.back();
    mu_max_vec.pop_back();

    Nc_vec[id] = Nc_vec.back();
    Nc_vec.pop_back();

    B_vec[id] = B_vec.back();
    B_vec.pop_back();

    chl_vec[id] = chl_vec.back();
    chl_vec.pop_back();

    p_id_vec[id] = p_id_vec.back();
    p_id_vec.pop_back();

    sp_id_vec[id] = sp_id_vec.back();
    sp_id_vec.pop_back();

    lt_vec[id] = lt_vec.back();
    lt_vec.pop_back();

    lo_vec[id] = lo_vec.back();
    lo_vec.pop_back();

    To_vec[id] = To_vec.back();
    To_vec.pop_back();

    ke_vec[id] = ke_vec.back();
    ke_vec.pop_back();
    if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
      Zo_vec[id] = Zo_vec.back();
      Zo_vec.pop_back();
    }
    c++;
  }
  int n_update = p_id_vec.size();

  mu_max_vec.insert(mu_max_vec.end(), repro_mu.begin(), repro_mu.end());
  Nc_vec.insert(Nc_vec.end(), repro_Nc.begin(), repro_Nc.end());
  B_vec.insert(B_vec.end(), repro_B.begin(), repro_B.end());
  chl_vec.insert(chl_vec.end(), repro_chl.begin(), repro_chl.end());
  if (GT == "2" | GT == "3" | GT == "4" | GT == "5") {
    Zo_vec.insert(Zo_vec.end(), repro_Zo.begin(), repro_Zo.end());
  }
  p_id_vec.insert(p_id_vec.end(), repro_p_id_child.begin(),
                  repro_p_id_child.end());
  sp_id_vec.insert(sp_id_vec.end(), repro_sp_id.begin(), repro_sp_id.end());
  lt_vec.insert(lt_vec.end(), repro_lt.begin(), repro_lt.end());
  lo_vec.insert(lo_vec.end(), repro_lo.begin(), repro_lo.end());
  To_vec.insert(To_vec.end(), repro_To.begin(), repro_To.end());
  ke_vec.insert(ke_vec.end(), ke_rep.begin(), ke_rep.end());
  return n_update;
}

struct result {
  robin_hood::unordered_map<int, vec_f> lt_dict;
  robin_hood::unordered_map<int, vec_f> lo_dict;
  robin_hood::unordered_map<int, vec_i> p_id_dict;
};

auto pos_mapping(vec_f& lat_trajs, vec_f& lon_trajs, vec_i& free_keys_vec,
                 double step_d, int lenlo0, int lenlt0) {
  robin_hood::unordered_map<int, vec_f> lat_dict;
  robin_hood::unordered_map<int, vec_f> lon_dict;
  robin_hood::unordered_map<int, vec_i> pid_dict;
  double mid_step0 = step_d / 2;
  for (int i = 0; i < lat_trajs.size(); ++i) {
    double lon = lon_trajs[i];
    double lat = lat_trajs[i];
    int k = free_keys_vec[i];
    int lat_loc1 = round((lat - mid_step0) / step_d);
    int lon_loc1 = round((lon - mid_step0) / step_d);
    lat_loc1 = std::clamp(lat_loc1, 0, lenlt0 - 1);
    lon_loc1 = std::clamp(lon_loc1, 0, lenlo0 - 1);
    int key_loc = lat_loc1 * lenlo0 + lon_loc1;
    lat_dict[key_loc].push_back(lat);
    lon_dict[key_loc].push_back(lon);
    pid_dict[key_loc].push_back(i);
  }
  return result{lat_dict, lon_dict, pid_dict};
}

auto pos_mapping_bis(vec_f& lat_trajs, vec_f& lon_trajs, vec_i& free_keys_vec,
                     vec_i& keys_vec) {
  robin_hood::unordered_map<int, vec_f> lat_dict;
  robin_hood::unordered_map<int, vec_f> lon_dict;
  robin_hood::unordered_map<int, vec_i> pid_dict;
  for (int i = 0; i < lat_trajs.size(); ++i) {
    double lon = lon_trajs[i];
    double lat = lat_trajs[i];
    int key_loc = keys_vec[i];
    auto& lat_vec = lat_dict[key_loc];
    auto& lon_vec = lon_dict[key_loc];
    auto& pid_vec = pid_dict[key_loc];

    lat_vec.emplace_back(lat);
    lon_vec.emplace_back(lon);
    pid_vec.emplace_back(i);
  }
  return result{lat_dict, lon_dict, pid_dict};
}

result pos_mapping_parallel(const vec_f& lat_trajs, const vec_f& lon_trajs,
                            const vec_i& free_keys_vec, const vec_i& keys_vec) {
  int nthreads = omp_get_max_threads();

  // Thread-local maps
  std::vector<robin_hood::unordered_map<int, vec_f>> lat_thread(nthreads);
  std::vector<robin_hood::unordered_map<int, vec_f>> lon_thread(nthreads);
  std::vector<robin_hood::unordered_map<int, vec_i>> pid_thread(nthreads);

#pragma omp parallel
  {
    int tid = omp_get_thread_num();

#pragma omp for
    for (int i = 0; i < lat_trajs.size(); ++i) {
      int key_loc = keys_vec[i];

      lat_thread[tid][key_loc].emplace_back(lat_trajs[i]);
      lon_thread[tid][key_loc].emplace_back(lon_trajs[i]);
      pid_thread[tid][key_loc].emplace_back(i);
    }
  }

  // Merge thread-local maps
  robin_hood::unordered_map<int, vec_f> lat_dict;
  robin_hood::unordered_map<int, vec_f> lon_dict;
  robin_hood::unordered_map<int, vec_i> pid_dict;

  for (int t = 0; t < nthreads; ++t) {
    for (auto& [k, v] : lat_thread[t]) {
      auto& lat_vec = lat_dict[k];
      lat_vec.insert(lat_vec.end(), v.begin(), v.end());
    }
    for (auto& [k, v] : lon_thread[t]) {
      auto& lon_vec = lon_dict[k];
      lon_vec.insert(lon_vec.end(), v.begin(), v.end());
    }
    for (auto& [k, v] : pid_thread[t]) {
      auto& pid_vec = pid_dict[k];
      pid_vec.insert(pid_vec.end(), v.begin(), v.end());
    }
  }

  return result{lat_dict, lon_dict, pid_dict};
}

result pos_mapping_mpi(const std::vector<float>& lat_trajs,
                       const std::vector<float>& lon_trajs,
                       const std::vector<int>& keys_vec, MPI_Comm comm) {
  int rank, nprocs;
  MPI_Comm_rank(comm, &rank);
  MPI_Comm_size(comm, &nprocs);

  // --- Local map
  robin_hood::unordered_map<int, std::vector<float>> lat_local;
  robin_hood::unordered_map<int, std::vector<float>> lon_local;
  robin_hood::unordered_map<int, std::vector<int>> pid_local;

  for (size_t i = 0; i < lat_trajs.size(); ++i) {
    int key_loc = keys_vec[i];
    lat_local[key_loc].emplace_back(lat_trajs[i]);
    lon_local[key_loc].emplace_back(lon_trajs[i]);
    pid_local[key_loc].emplace_back(i);
  }

  // --- Flatten maps into arrays for MPI communication
  std::vector<int> keys_local, pid_local_flat;
  std::vector<float> lat_local_flat, lon_local_flat;

  for (auto& [k, v] : lat_local) {
    for (float x : v) {
      keys_local.push_back(k);
      lat_local_flat.push_back(x);
    }
  }
  for (auto& [k, v] : lon_local) {
    for (float x : v) lon_local_flat.push_back(x);
  }
  for (auto& [k, v] : pid_local) {
    for (int x : v) pid_local_flat.push_back(x);
  }

  // --- Gather counts from all ranks to root
  int local_count = keys_local.size();
  std::vector<int> recv_counts(nprocs);
  MPI_Gather(&local_count, 1, MPI_INT, recv_counts.data(), 1, MPI_INT, 0, comm);

  std::vector<int> displs(nprocs, 0);
  int total_count = 0;
  if (rank == 0) {
    for (int i = 0; i < nprocs; ++i) {
      displs[i] = total_count;
      total_count += recv_counts[i];
    }
  }

  // --- Gather arrays to root
  std::vector<int> keys_all(total_count);
  std::vector<int> pid_all(total_count);
  std::vector<float> lat_all(total_count);
  std::vector<float> lon_all(total_count);

  MPI_Gatherv(keys_local.data(), local_count, MPI_INT, keys_all.data(),
              recv_counts.data(), displs.data(), MPI_INT, 0, comm);
  MPI_Gatherv(pid_local_flat.data(), local_count, MPI_INT, pid_all.data(),
              recv_counts.data(), displs.data(), MPI_INT, 0, comm);
  MPI_Gatherv(lat_local_flat.data(), local_count, MPI_FLOAT, lat_all.data(),
              recv_counts.data(), displs.data(), MPI_FLOAT, 0, comm);
  MPI_Gatherv(lon_local_flat.data(), local_count, MPI_FLOAT, lon_all.data(),
              recv_counts.data(), displs.data(), MPI_FLOAT, 0, comm);

  // --- Rebuild dict at root
  result out;
  if (rank == 0) {
    for (int i = 0; i < total_count; ++i) {
      int k = keys_all[i];
      out.lt_dict[k].push_back(lat_all[i]);
      out.lo_dict[k].push_back(lon_all[i]);
      out.p_id_dict[k].push_back(pid_all[i]);
    }
  }

  return out;  // only valid at rank 0
}

void updating_positions(int n_update, vec_i& p_id_vec, vec& lt_vec, vec& lo_vec,
                        vec& B_vec, vec_i& ke_vec, vec_f& lat_traj,
                        vec_f& lon_traj, vec_i& ke_traj, vec& flows1,
                        vec& flows2, vec& flows3, vec& flows4, vec& flows1_p,
                        vec& flows2_p, vec& flows3_p, vec& flows4_p) {
  double flow1 = 0;
  double flow2 = 0;
  double flow3 = 0;
  double flow4 = 0;
  int flow1_p = 0;
  int flow2_p = 0;
  int flow3_p = 0;
  int flow4_p = 0;
  for (int i = 0; i < n_update; ++i) {
    double p_lt = lt_vec[i];
    double p_lo = lo_vec[i];
    int u = p_id_vec[i];
    double n_lt = lat_traj[u];
    double n_lo = lon_traj[u];
    int n_ke = ke_traj[u];
    if (abs(p_lt - n_lt) > 150000) {
      cout << "error update" << '\n';
      cout << u << '\n';
    }
    lt_vec[i] = n_lt;
    lo_vec[i] = n_lo;
    ke_vec[i] = n_ke;
    bool co1 = p_lt < 2.5 * pow(10.0, 6);
    bool co2 = p_lo < 0.5 * pow(10.0, 7);
    bool co3 = n_lt < 2.5 * pow(10.0, 6);
    bool co4 = n_lo < 0.5 * pow(10.0, 7);
    if (co1 & co2 & co3 & !co4) {
      flow1 += B_vec[i];
      flow1_p++;
    } else if (co1 & !co2 & co3 & co4) {
      flow2 += B_vec[i];
      flow2_p++;
    } else if (!co1 & co2 & !co3 & !co4) {
      flow3 += B_vec[i];
      flow3_p++;
    } else if (!co1 & !co2 & !co3 & co4) {
      flow4 += B_vec[i];
      flow4_p++;
    }
  }
  flows1.push_back(flow1);
  flows2.push_back(flow2);
  flows3.push_back(flow3);
  flows4.push_back(flow4);
  flows1_p.push_back(flow1_p);
  flows2_p.push_back(flow2_p);
  flows3_p.push_back(flow3_p);
  flows4_p.push_back(flow4_p);
}

robin_hood::unordered_map<int, vec> initiate_species_map(int leno,
                                                         int n_species_tot) {
  robin_hood::unordered_map<int, vec> species_map;
  for (int s0 = 0; s0 < n_species_tot; ++s0) {
    for (int i = 0; i < leno; ++i) {
      species_map[s0].push_back(0);
    }
  }
  return species_map;
}

robin_hood::unordered_map<int, vec> initiate_follow_B_species(int n_species_tot,
                                                              int n_steps) {
  robin_hood::unordered_map<int, vec> follow_B_species;
  for (int s0 = 0; s0 < n_species_tot; ++s0) {
    for (int t = 0; t < n_steps; ++t) {
      follow_B_species[s0].push_back(0);
    }
  }
  return follow_B_species;
}

void follow_particles_update(
    int reboot, vec_i& alives_pid, vec_i& alives,
    robin_hood::unordered_map<int, vec_f>& follow_part_lat,
    robin_hood::unordered_map<int, vec_f>& follow_part_lon,
    robin_hood::unordered_map<int, vec_i>& follow_part_sp,
    robin_hood::unordered_map<int, vec_i>& follow_part_pid,
    robin_hood::unordered_map<int, vec_f>& follow_part_T,
    robin_hood::unordered_map<int, vec_f>& follow_part_N,
    robin_hood::unordered_map<int, vec_f>& follow_part_L,
    robin_hood::unordered_map<int, vec_i>& follow_part_ke,
    robin_hood::unordered_map<int, vec_f>& follow_part_B,
    robin_hood::unordered_map<int, int>& follow_part_current_pid,
    robin_hood::unordered_set<int>& tracked_pids, vec_i& deaths,
    vec_i& repro_p_id_parents, vec_i& repro_p_id_child, vec& repro_lt,
    vec& repro_lo, vec_i& repro_sp_id, vec& lt_rep, vec& repro_B, vec& lt_vec,
    vec& lo_vec, vec_i& sp_id_vec, vec_i& p_id_vec, vec_i& p_id_vec_copy,
    vec_i& ke_vec, vec& Nut_vec, vec& Temp_vec, vec& Rad_vec, vec_i& ke_rep,
    vec& B_vec, int t, const int n_trajs_tot, int append) {
  int n_alives = alives.size();
  cout << "n_alives" << endl;
  cout << n_alives << endl;
  vec_i to_erase;

  robin_hood::unordered_set<int> dead_set;
  dead_set.reserve(deaths.size());
  for (int id : deaths) dead_set.insert(p_id_vec_copy[id]);

  robin_hood::unordered_map<int, int> repro_map;
  repro_map.reserve(repro_p_id_parents.size());
  for (int j = 0; j < repro_p_id_parents.size(); ++j)
    repro_map[repro_p_id_parents[j]] = j;

  robin_hood::unordered_map<int, int> pid_to_index;
  pid_to_index.reserve(p_id_vec.size());
  for (int j = 0; j < p_id_vec.size(); ++j) pid_to_index[p_id_vec[j]] = j;

  for (int i = 0; i < n_alives; ++i) {
    int id = alives[i];
    int pid_al = alives_pid[i];
    int ntraj = follow_part_pid[id].size();
    int pid = follow_part_pid[id][ntraj - 1];

    bool c1 = dead_set.contains(pid);
    if (c1) {
      to_erase.push_back(i);
      if (reboot == 1) {
        cout << "erase: " << i << endl;
      } else {
        auto repro_it = repro_map.find(pid);
        if (repro_it != repro_map.end()) {
          int index = repro_it->second;
          int new_pid = repro_p_id_child[index];
          double lat_repl = repro_lt[index];
          if (abs(lat_repl - lt_rep[index]) > 100000) {
            cout << "error dupli" << endl;
            cout << abs(lat_repl - lt_rep[index]) << endl;
          }
          alives_pid[i] = new_pid;
          if (append == 1) {
            follow_part_lat[id].push_back(repro_lt[index]);
            follow_part_lon[id].push_back(repro_lo[index]);
            follow_part_sp[id].push_back(repro_sp_id[index]);
            int repro_p_id = repro_p_id_child[index];
            follow_part_pid[id].push_back(repro_p_id);
            int loca = ke_rep[index];
            follow_part_N[id].push_back(Nut_vec[loca]);
            follow_part_T[id].push_back(Temp_vec[loca]);
            follow_part_L[id].push_back(Rad_vec[loca]);
            follow_part_ke[id].push_back(loca);
            follow_part_B[id].push_back(repro_B[index]);
            int old_pid_r = follow_part_current_pid[id];
            tracked_pids.erase(old_pid_r);
            tracked_pids.insert(repro_p_id);
            follow_part_current_pid[id] = repro_p_id;
          }
        } else {
          if (append == 1) {
            auto pid_it = pid_to_index.find(pid);

            if (pid_it == pid_to_index.end()) {
              cout << "ERROR: pid not found: " << pid << '\n';
              cout << follow_part_pid[id][ntraj - 1] << '\n';
              cout << follow_part_pid[id][ntraj - 2] << '\n';

              continue;
            }
            int ind0 = pid_it->second;
            follow_part_lat[id].push_back(lt_vec[ind0]);
            follow_part_lon[id].push_back(lo_vec[ind0]);
            follow_part_sp[id].push_back(sp_id_vec[ind0]);
            follow_part_pid[id].push_back(p_id_vec[ind0]);
            int loc = ke_vec[ind0];
            follow_part_N[id].push_back(Nut_vec[loc]);
            follow_part_T[id].push_back(Temp_vec[loc]);
            follow_part_L[id].push_back(Rad_vec[loc]);
            follow_part_ke[id].push_back(loc);
            follow_part_B[id].push_back(B_vec[ind0]);
            int old_pid_n = follow_part_current_pid[id];
            tracked_pids.erase(old_pid_n);
            tracked_pids.insert(pid);
            follow_part_current_pid[id] = pid;
            alives_pid[i] = pid;
          }
        }
      }
    }
    int nerase = to_erase.size();
    for (int k = nerase - 1; k >= 0; k--) {
      int i = to_erase[k];
      int ide = alives[i];

      auto it_cur = follow_part_current_pid.find(ide);
      if (it_cur != follow_part_current_pid.end()) {
        tracked_pids.erase(it_cur->second);     // <-- retire dead pid
        follow_part_current_pid.erase(it_cur);  // <-- drop dead entry
      }

      alives[i] = alives.back();
      alives.pop_back();
      alives_pid[i] = alives_pid.back();
      alives_pid.pop_back();
    }
  }

  void write_follow_file(string name, string suffix,
                         robin_hood::unordered_map<int, vec_f> & follow_map) {
    ofstream follow_file;
    follow_file.open(name + "_" + suffix + ".txt");

    for (int ida = 0; ida < follow_map.size(); ++ida) {
      auto it = follow_map.find(ida);

      if (it == follow_map.end() || it->second.empty()) {
        cout << "empty key found: " << ida << endl;
        follow_file << "\n";
        continue;
      }

      for (float elem : it->second) {
        follow_file << elem << " ";
      }

      follow_file << "\n";
    }

    follow_file.close();
  }

  void write_follow_file_i(string name, string suffix,
                           robin_hood::unordered_map<int, vec_i> & follow_map) {
    ofstream follow_file;
    follow_file.open(name + "_" + suffix + ".txt");

    for (int ida = 0; ida < follow_map.size(); ++ida) {
      auto it = follow_map.find(ida);

      if (it == follow_map.end() || it->second.empty()) {
        cout << "empty key found: " << ida << endl;
        follow_file << "\n";
        continue;
      }

      for (float elem : it->second) {
        follow_file << elem << " ";
      }

      follow_file << "\n";
    }

    follow_file.close();
  }

  void write_follow_file_bis(string name, string suffix,
                             robin_hood::unordered_map<int, int> & follow_map) {
    ofstream follow_file;
    follow_file.open(name + "_" + suffix + ".txt");

    for (int ida = 0; ida < follow_map.size(); ++ida) {
      auto it = follow_map.find(ida);

      if (it == follow_map.end()) {
        cout << "empty key found: " << ida << endl;
        follow_file << "\n";
        continue;
      }

      follow_file << it->second << "\n";
    }

    follow_file.close();
  }

  void write_flow_file(string name, string suffix, vec & flows) {
    ofstream flow_file;
    flow_file.open(name + "_" + suffix + ".txt");
    for (double element : flows) {
      flow_file << element;
      flow_file << " ";
    }
    flow_file.close();
  }

  void write_follow_B_species(
      string name, string suffix,
      robin_hood::unordered_map<int, vec> & follow_B_species, int n_species_tot,
      int n_steps) {
    ofstream file1;
    file1.open(name + "_" + suffix + ".txt");
    for (int i = 0; i < n_species_tot; ++i) {
      for (int t = 0; t < follow_B_species[i].size(); ++t) {
        double value = follow_B_species[i][t];
        file1 << value;
        file1 << " ";
      }
      file1 << "\n";
    }
    file1.close();
  }

  void redistribute_zoo(vec & Zo_vec,
                        robin_hood::unordered_map<int, double> & Ztr_dict,
                        vec_i & ke_vec, vec_i & NP_mat_vec) {
    int counter = 0;
    int n_p = Zo_vec.size();

    for (int i = 0; i < n_p; ++i) {
      int indi_p = ke_vec[i];
      if (Ztr_dict.find(indi_p) != Ztr_dict.end()) {
        if (NP_mat_vec[indi_p] > 0) {
          double n_divi = NP_mat_vec[indi_p];
          Zo_vec[i] += Ztr_dict[indi_p] / n_divi;
          counter++;
        }
      }
    }
  }
