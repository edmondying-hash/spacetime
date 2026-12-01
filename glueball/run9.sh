#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs9
OMP_NUM_THREADS=20 ./su2_v4 -Ls 24 -Lt 32 -beta 2.6 -therm 800 -ncfg 2000 \
  -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmears 4,15,30 \
  -flow_every 0 -slabsw 1 \
  -out runs9/b2.6_L24_s3.bin > runs9/b2.6_L24_s3.log 2>&1
echo ALLDONE > runs9/DONE
