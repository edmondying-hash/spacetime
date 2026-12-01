#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs8
J=" -Ls 20 -Lt 24 -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmears 4,15,30 -flow_every 0 -slabsw 1 "
OMP_NUM_THREADS=7 ./su2_v4 $J -beta 2.3 -therm 600 -ncfg 2000 -out runs8/b2.3_L20_s3.bin > runs8/b2.3_L20_s3.log 2>&1 &
P1=$!
OMP_NUM_THREADS=7 ./su2_v4 $J -beta 2.4 -therm 600 -ncfg 2000 -out runs8/b2.4_L20_s3.bin > runs8/b2.4_L20_s3.log 2>&1 &
P2=$!
OMP_NUM_THREADS=6 ./su2_v4 $J -beta 2.5 -therm 600 -ncfg 1600 -out runs8/b2.5_L20_s3.bin > runs8/b2.5_L20_s3.log 2>&1 &
P3=$!
wait $P1 $P2 $P3
echo ALLDONE > runs8/DONE
