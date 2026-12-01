#!/bin/bash
# run28.sh -- beta=2.4, 20^3x40: matched-volume rung (sqrt(sigma)L = 5.55).
cd $HOME/massgap/lgt
mkdir -p runs28
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2 3 4 5; do
  ./su2_v5 -Ls 20 -Lt 40 -beta 2.4 -therm 1000 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261301 + 101*c)) \
    -out runs28/b2.4_L20_c${c}.bin > runs28/b2.4_L20_c${c}.log 2>&1
  touch runs28/chunk${c}.done
done
echo ALLDONE > runs28/DONE
