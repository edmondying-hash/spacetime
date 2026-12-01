#!/bin/bash
# waits for the 2.4/2.5 180k jobs, then scans the v5 operator basis at beta=2.6
cd $HOME/massgap/lgt
mkdir -p runs13
while [ ! -f runs12/DONE ]; do sleep 60; done
sleep 30
OMP_NUM_THREADS=20 ./su2_v5 -Ls 12 -Lt 16 -beta 2.6 -therm 800 -ncfg 20000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241117 \
  -out runs13/b2.6_L12_v5.bin > runs13/b2.6_L12_v5.log 2>&1
echo ALLDONE > runs13/DONE
