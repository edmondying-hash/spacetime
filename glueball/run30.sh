#!/bin/bash
# run30.sh -- beta=2.6, 40^3x48: volume-convergence check for m0(32)=0.534.
# sqrt(sigma)L = 6.5.  If m0 holds, 0.534 is the beta=2.6 mass; if it drifts,
# L=32 was still too small and no amount of statistics would have shown it.
cd $HOME/massgap/lgt
mkdir -p runs30
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2; do
  ./su2_v5 -Ls 40 -Lt 48 -beta 2.6 -therm 1000 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261501 + 101*c)) \
    -out runs30/b2.6_L40_c${c}.bin > runs30/b2.6_L40_c${c}.log 2>&1
  touch runs30/chunk${c}.done
done
echo ALLDONE > runs30/DONE
