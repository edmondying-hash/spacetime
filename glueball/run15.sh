#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs15
OMP_NUM_THREADS=20 ./su2_v5 -Ls 12 -Lt 16 -beta 2.6 -therm 800 -ncfg 45000 -nskip 10   -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241121   -out runs15/b2.6_L12_v5b.bin > runs15/b2.6_L12_v5b.log 2>&1
echo ALLDONE > runs15/DONE
