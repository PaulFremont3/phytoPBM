# Compiler
CXX = mpicxx
#CXX= g++

#export NETCDF_INCDIR=$(nc-config --includedir)
#export NETCDF_LIBDIR=$(nc-config --libdir)

# Flags openMP
#CFLAGS  = -I$(NETCDF_INCDIR)  -I$(HDF5_INCDIR) -I$(SZIP_INCDIR) -O3 -fopenmp -Wl,-rpath,$(NETCDF_LIBDIR):$(HDF5_LIBDIR)

#LDFLAGS =  -L$(NETCDF_LIBDIR) -L$(HDF5_LIBDIR) -L$(SZIP_LIBDIR) -lnetcdf -lhdf5 -lsz -lz -ldl -lm -fopenmp #-lhdf5_hl
# Flags serial
LDFLAGS = -L$(NETCDF_LIBDIR) -L$(NETCDF_CXX_LIBDIR) -Wl,-rpath,$(NETCDF_LIBDIR):$(NETCDF_CXX_LIBDIR) -lnetcdf -lnetcdf_c++4 -fopenmp #-fsanitize=address
CFLAGS = -I$(NETCDF_INCDIR) -I$(NETCDF_CXX_INCDIR) -Inetcdf -Inetcdf_c++4 -O3 -fopenmp #-fsanitize=address

# Source file
SOURCE = double_gyre_ecological_model_north_atlantic.cpp

# Target executable
TARGET = double_gyre_ecological_model_north_atlantic.exe

all: $(TARGET)

$(TARGET): $(SOURCE)
	$(CXX) $(CFLAGS) -o $@ $^ $(LDFLAGS)
