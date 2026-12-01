#!/bin/bash
cd $HOME/massgap/lgt
OMP_NUM_THREADS=20 ./su2_v4 -Ls 20 -Lt 24 -beta 2.5 -therm 600 \
   -ncfg 1600 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
   -lsmears 15,30 -flow_every 0 -slabsw 1 \
   -out runs7/b2.5_L20_s2.bin > runs7/b2.5_L20_s2.log 2>&1
echo ALLDONE > runs7/DONE
