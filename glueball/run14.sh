#!/bin/bash
# v5 operator basis at the three lower couplings, after the beta=2.6 scan
cd $HOME/massgap/lgt
mkdir -p runs14
while [ ! -f runs13/DONE ]; do sleep 60; done
sleep 20
COMMON="-Ls 12 -Lt 16 -therm 800 -ncfg 45000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1"
OMP_NUM_THREADS=7 ./su2_v5 $COMMON -beta 2.3 -seed 20241118 -out runs14/b2.3_L12_v5.bin > runs14/b2.3_L12_v5.log 2>&1 &
OMP_NUM_THREADS=7 ./su2_v5 $COMMON -beta 2.4 -seed 20241119 -out runs14/b2.4_L12_v5.bin > runs14/b2.4_L12_v5.log 2>&1 &
OMP_NUM_THREADS=6 ./su2_v5 $COMMON -beta 2.5 -seed 20241120 -out runs14/b2.5_L12_v5.bin > runs14/b2.5_L12_v5.log 2>&1 &
wait
echo ALLDONE > runs14/DONE
