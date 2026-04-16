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


using namespace std;
using namespace netCDF;
using namespace netCDF::exceptions;
typedef vector<double>   vec;
typedef vector<int>   vec_i;
typedef vector<string>   vec_s;


vec read_nc_day(string type,string field, string N_traj, string t, string set, string ny){
  string pos_file="../Trajectories/trajectories"+field+"_"+N_traj+"_"+set+"/double_gyre"+field+"_"+type+"_"+set+"_"+ny+"_"+N_traj+"_"+t+".nc";
  static const int NY = 2000000;
  float dataIn [NY];
  NcFile dataFile(pos_file, NcFile::read);
  //Retrieve the variable named "data"
  NcVar data=dataFile.getVar(type);
  data.getVar(dataIn);
  vec dataOut(begin(dataIn), end(dataIn));
  return dataOut;
}

vec_i read_nc_day_i(string type,string field, string N_traj, string t, string set, string ny){
  string pos_file="../Trajectories/trajectories"+field+"_"+N_traj+"_"+set+"/double_gyre"+field+"_"+type+"_"+set+"_"+ny+"_"+N_traj+"_"+t+".nc";
  static const int NY = 2000000;
  int dataIn [NY];
  NcFile dataFile(pos_file, NcFile::read);
  //Retrieve the variable named "data"
  NcVar data=dataFile.getVar(type);
  data.getVar(dataIn);
  vec_i dataOut(begin(dataIn), end(dataIn));
  return dataOut;
}

void write_vector_to_nc(const std::string &filename, const std::vector<int> &data) {
    try {
        // Create a new NetCDF file (replace if exists)
        NcFile dataFile(filename, NcFile::replace);

        // Define dimension (length of the vector)
        NcDim dim = dataFile.addDim("dim_key", data.size());

        // Define variable
        NcVar var = dataFile.addVar("key", ncInt, dim);

        // Write the data
        var.putVar(data.data());

        //std::cout << "Successfully wrote vector to " << filename << std::endl;

    } catch (NcException &e) {
        std::cerr << "NetCDF error: " << e.what() << std::endl;
    }
}

//void write_vec_i(string name,const std::vector<int> &veci)
//{
 // ofstream file;
  //file.open(name+".txt");
  //for (int element: veci){
  //  file << element;
  //  file << " ";
 // }
  //file.close();
//}

int main(int argc, char *argv[]) {
	int n_steps=365;
	int tot_trajs=71;
	const int lenlo=125;
	const int lenlt=145;
	string N_traj="2M"; 
	string field="_na_eddies_K1000";
	string nytraj="1.0";
	double step_d = 5*pow(10.0, 6)/(lenlo);
	double mid_step=step_d/2;
	for (int t=0; t<n_steps; ++t) {
		string tstep=std::to_string(t);
		for (int i=0; i<tot_trajs; ++i){
                    string setx=to_string(i);
                    vec lat_traj = read_nc_day("lat", field , N_traj, tstep, "set"+setx, nytraj);
                    vec lon_traj = read_nc_day("lon", field , N_traj, tstep, "set"+setx, nytraj);
		    vec_i key_locs;
		    for (int i=0; i<lat_traj.size(); ++i) {
                	double lon = lon_traj[i];
                	double lat = lat_traj[i];
                	int lat_loc=round((lat-mid_step)/step_d);
                	int lon_loc=round((lon-mid_step)/step_d);
                	lat_loc = std::clamp(lat_loc, 0, lenlt - 1);
                	lon_loc = std::clamp(lon_loc, 0, lenlo - 1);
                	int key_loc =lon_loc*lenlt + lat_loc;
			key_locs.push_back(key_loc);
		    }
		    string filename="../Trajectories/trajectories"+field+"_"+N_traj+"_set"+setx+"/double_gyre_na_eddies_K1000_key_set"+setx+"_1.0_2M_"+tstep+".nc";
		    write_vector_to_nc(filename,key_locs);
		     //write_vec_i(filename, key_locs);
		    //vec_i test= read_nc_day_i("key", field , N_traj, tstep, "set"+setx, nytraj);
		    //for (int i=0; i<lat_traj.size(); ++i) {
		//	cout << test[i] << endl;
		  //  }
		}
	}
}
