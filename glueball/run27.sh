#!/bin/bash
# run27.sh -- beta=2.3, 16^3x32: matched-volume rung (sqrt(sigma)L = 6.0).
# RESULTS13 showed beta=2.6 below sqrt(sigma)L~4.5 reads 2.3-2.7 sqrt(sigma)
# instead of 3.3.  This rung puts beta=2.3 well above that threshold so its
# a^2 point is not contaminated by the same finite-volume state.
cd $HOME/massgap/lgt
mkdir -p runs27
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2 3 4 5; do
  ./su2_v5 -Ls 16 -Lt 32 -beta 2.3 -therm 1000 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261201 + 101*c)) \
    -out runs27/b2.3_L16_c${c}.bin > runs27/b2.3_L16_c${c}.log 2>&1
  touch runs27/chunk${c}.done
done
echo ALLDONE > runs27/DONE
