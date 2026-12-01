#!/bin/bash
# run19.sh -- v6 basis at beta=2.6 on the 12^3x16 volume, matching the v5
# L=12 point. This is the missing cell: it separates "the 2.6 shift is the
# operator set" from "the 2.6 shift is the 16^3x24 box".
cd $HOME/massgap/lgt
mkdir -p runs19
OMP_NUM_THREADS=20 ./su2_v6 -Ls 12 -Lt 16 -beta 2.6 -therm 800 -ncfg 45000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241130 \
  -out runs19/b2.6_L12_v6.bin > runs19/b2.6_L12_v6.log 2>&1
echo ALLDONE > runs19/DONE
