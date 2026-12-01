#!/bin/bash
# run24.sh -- beta_s=2.6 beta_t=6.8 (xi=2.00), 16^3x48, 50,000 configs.
# Purpose: twice the temporal resolution at the same physical extent (24 a_s)
# so the beta=2.6 curve can be fitted with a 2-3 state model instead of read
# off a window.  The 16^3 box is chosen so sigma a_s a_t comes off the same
# ensemble (R up to 8) and the 12^3 volume check is available.
# Smoke: 1.98 s/cfg at these settings -> 50,000 * 1.98 = 99,000 s = 27.5 h.
cd $HOME/massgap/lgt
mkdir -p runs24
export OMP_NUM_THREADS=20
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
./su2_v9 -Ls 16 -Lt 48 -beta 2.6 -betat 6.8 -therm 800 -ncfg 50000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241212 \
  -out runs24/b2.6_L16_Lt48_a2_50k.bin > runs24/b2.6_L16_Lt48_a2_50k.log 2>&1
echo ALLDONE > runs24/DONE
