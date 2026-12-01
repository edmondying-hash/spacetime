#!/bin/bash
cd $HOME/massgap/lgt
OMP_NUM_THREADS=20 ./su2_v4 -Ls 20 -Lt 24 -beta 2.5 -therm 600 \
   -ncfg 1600 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
   -lsmears 15 -flow_every 0 -slabsw 1 \
   -out runs6/b2.5_L20.bin > runs6/b2.5_L20.log 2>&1
echo ALLDONE > runs6/DONE
