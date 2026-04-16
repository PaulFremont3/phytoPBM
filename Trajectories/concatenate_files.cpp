#include <netcdf>
#include <iostream>
#include <vector>
#include <string>

using namespace netCDF;
using namespace netCDF::exceptions;

int main() {

    const int I_MAX = 70;
    const int J_MAX = 364;
    const size_t N = 2000000;  // 2M values per file

    for (int j = 0; j <= J_MAX; ++j) {

        std::cout << "Processing j = " << j << std::endl;

        // Total size after concatenation
        size_t total_size = (I_MAX + 1) * N;

        // Create output file
        std::string outname =
            "trajectories_na_eddies_K1000_2M_" + std::to_string(j) + ".nc";

        NcFile outFile(outname, NcFile::replace);

        NcDim dim = outFile.addDim("n", total_size);

        NcVar latVar = outFile.addVar("lat", ncDouble, dim);
        NcVar lonVar = outFile.addVar("lon", ncDouble, dim);
        NcVar keyVar = outFile.addVar("key", ncDouble, dim);

        size_t offset = 0;

        for (int i = 0; i <= I_MAX; ++i) {

            std::string base =
                "trajectories_na_eddies_K1000_2M_set" + std::to_string(i) + "/";

            std::string latFile =
                base + "double_gyre_na_eddies_K1000_lat_set" +
                std::to_string(i) + "_1.0_2M_" + std::to_string(j) + ".nc";

            std::string lonFile =
                base + "double_gyre_na_eddies_K1000_lon_set" +
                std::to_string(i) + "_1.0_2M_" + std::to_string(j) + ".nc";

            std::string keyFile =
                base + "double_gyre_na_eddies_K1000_key_set" +
                std::to_string(i) + "_1.0_2M_" + std::to_string(j) + ".nc";

            try {

                NcFile latNc(latFile, NcFile::read);
                NcFile lonNc(lonFile, NcFile::read);
                NcFile keyNc(keyFile, NcFile::read);

                NcVar latIn = latNc.getVar("lat");
                NcVar lonIn = lonNc.getVar("lon");
                NcVar keyIn = keyNc.getVar("key");

                std::vector<double> lat(N);
                std::vector<double> lon(N);
                std::vector<double> key(N);

                latIn.getVar(lat.data());
                lonIn.getVar(lon.data());
                keyIn.getVar(key.data());

                std::vector<size_t> start = {offset};
                std::vector<size_t> count = {N};

                latVar.putVar(start, count, lat.data());
                lonVar.putVar(start, count, lon.data());
                keyVar.putVar(start, count, key.data());

                offset += N;

            } catch (NcException& e) {
                std::cerr << "Error reading i=" << i
                          << " j=" << j << std::endl;
                std::cerr << e.what() << std::endl;
                return 1;
            }
        }
    }

    return 0;
}
