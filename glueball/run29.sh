#!/bin/bash
# run29.sh -- beta=2.5, 24^3x48: matched-volume rung (sqrt(sigma)L = 5.00).
cd $HOME/massgap/lgt
mkdir -p runs29
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2 3 4 5; do
  ./su2_v5 -Ls 24 -Lt 48 -beta 2.5 -therm 1000 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261401 + 101*c)) \
    -out runs29/b2.5_L24_c${c}.bin > runs29/b2.5_L24_c${c}.log 2>&1
  touch runs29/chunk${c}.done
done
echo ALLDONE > runs29/DONE
