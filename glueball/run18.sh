#!/bin/bash
# v6 basis (2x2, 4x4, 6x6) at the three lower couplings, L=12 Lt=16.
# Question: at beta=2.6 v6 moved m/sqrt(sigma) by 0.29-0.42 relative to v5.
# Is that a property of the basis (then it appears at every beta) or of the
# 16^3x24 box / 0.27 fm 4x4 operator at 2.6 (then it does not)?
cd $HOME/massgap/lgt
mkdir -p runs18
i=0
for b in 2.3 2.4 2.5; do
  i=$((i+1))
  seed=$((20241123 + i))
  tag=b${b}_L12_v6
  OMP_NUM_THREADS=20 ./su2_v6 -Ls 12 -Lt 16 -beta $b -therm 800 -ncfg 45000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed $seed \
    -out runs18/$tag.bin > runs18/$tag.log 2>&1
  echo ALLDONE > runs18/DONE_$tag
done
echo ALLDONE > runs18/DONE
