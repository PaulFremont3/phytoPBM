#!/bin/bash
for u in {1..9}; 
  do wget --no-check-certificate https://data.nodc.noaa.gov${1}0${u}_01.nc;
done
for u in {10..12};
  do wget --no-check-certificate https://data.nodc.noaa.gov${1}${u}_01.nc;
done
