#!/bin/bash
# run26.sh -- beta=2.6 v5 basis on 32^3 x 48: the comfort volume.
# sqrt(sigma)L = 5.18 -> torelon sigma*L = 0.838 a^-1 vs a glueball near 0.575 a^-1,
# a 1.4x separation instead of the 1.06x on L=24.  Same basis/settings as run23/run25.
cd $HOME/massgap/lgt
mkdir -p runs26
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2 3 4; do
  ./su2_v5 -Ls 32 -Lt 48 -beta 2.6 -therm 900 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261301 + 101*c)) \
    -out runs26/b2.6_L32_c${c}.bin > runs26/b2.6_L32_c${c}.log 2>&1
  touch runs26/chunk${c}.done
done
echo ALLDONE > runs26/DONE
