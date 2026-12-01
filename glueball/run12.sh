#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs12
COMMON="-Ls 12 -Lt 16 -therm 800 -ncfg 135000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1"
OMP_NUM_THREADS=10 ./su2_v4 $COMMON -beta 2.4 -seed 20241115 -out runs12/b2.4_L12_mass2.bin > runs12/b2.4_L12_mass2.log 2>&1 &
OMP_NUM_THREADS=10 ./su2_v4 $COMMON -beta 2.5 -seed 20241116 -out runs12/b2.5_L12_mass2.bin > runs12/b2.5_L12_mass2.log 2>&1 &
wait
echo ALLDONE > runs12/DONE
