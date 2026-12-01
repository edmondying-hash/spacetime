#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs10
export OMP_NUM_THREADS=20
./su2_v4 -Ls 12 -Lt 16 -beta 2.6 -therm 800 -ncfg 45000 \
  -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
  -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241111 \
  -out runs10/b2.6_L12_mass.bin > runs10/b2.6_L12_mass.log 2>&1
echo ALLDONE > runs10/DONE
