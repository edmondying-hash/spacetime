#!/bin/bash
# run31.sh -- beta=2.6, 32^3x48, 20,000 more configs to settle the fit at L=32.
#
# Why: RESULTS14 leaves beta=2.6 with a fit systematic larger than its error.
# At 4000 configs the free 2-state fit says m0 = 0.528 +- 0.066 (m1 ~ 1.5),
# the 1-state fit says 0.618 +- 0.036, and both have chi2/dof < 1 because the
# correlator is noise beyond t=6 (errors 0.14 / 0.21 / 0.45 at t=6,7,8).  6x the
# statistics pushes the usable tail to t~8-9 and gives the 2-state fit 6-7
# points instead of 4, which either validates it or kills it.
#
# Same binary, basis and settings as run23.sh/run25.sh/run26.sh.  Chunks of
# 2000 (5.8 h each) so a crash costs one chunk, not half a day.  Final sample
# = runs26 (4000) + runs31 (20000) = 24,000.
cd $HOME/massgap/lgt
mkdir -p runs31
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in $(seq 1 10); do
  ./su2_v5 -Ls 32 -Lt 48 -beta 2.6 -therm 900 -ncfg 2000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261601 + 137*c)) \
    -out runs31/b2.6_L32_c${c}.bin > runs31/b2.6_L32_c${c}.log 2>&1
  touch runs31/chunk${c}.done
done
echo ALLDONE > runs31/DONE
