#!/bin/bash
# 180k at beta=2.5 on the v5 basis: pushes the noise floor past t=4
cd $HOME/massgap/lgt
mkdir -p runs16
while [ ! -f runs15/DONE ]; do sleep 60; done
sleep 20
OMP_NUM_THREADS=20 ./su2_v5 -Ls 12 -Lt 16 -beta 2.5 -therm 800 -ncfg 180000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241122 \
  -out runs16/b2.5_L12_v5b.bin > runs16/b2.5_L12_v5b.log 2>&1
echo ALLDONE > runs16/DONE
