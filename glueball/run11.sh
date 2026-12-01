#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs11
COMMON="-Ls 12 -Lt 16 -therm 800 -ncfg 135000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1"
OMP_NUM_THREADS=10 ./su2_v4 $COMMON -beta 2.3 -seed 20241113 -out runs11/b2.3_L12_mass2.bin > runs11/b2.3_L12_mass2.log 2>&1 &
OMP_NUM_THREADS=10 ./su2_v4 $COMMON -beta 2.6 -seed 20241114 -out runs11/b2.6_L12_mass2.bin > runs11/b2.6_L12_mass2.log 2>&1 &
wait
echo ALLDONE > runs11/DONE
