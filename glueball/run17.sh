#!/bin/bash
# beta=2.6 on a 16^3x24 box with 6x6 loops: fixes the 0.81 fm box and the
# 0.27 fm operator that made the L=12 point unusable
cd $HOME/massgap/lgt
mkdir -p runs17
while [ ! -f runs16/DONE ]; do sleep 60; done
sleep 20
OMP_NUM_THREADS=20 ./su2_v6 -Ls 16 -Lt 24 -beta 2.6 -therm 800 -ncfg 20000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241123 \
  -out runs17/b2.6_L16_v6.bin > runs17/b2.6_L16_v6.log 2>&1
echo ALLDONE > runs17/DONE
