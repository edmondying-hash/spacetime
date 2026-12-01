#!/bin/bash
# run25.sh -- beta=2.6 v5 basis on 24^3 x 48, GLUEBALL-volume run.
#
# Why: RESULTS12 showed the 12^3 0++ ground state sits at 0.382 a^-1 = 2.36 sqrt(sigma),
# which matches the box torelon sigma*L (=0.314, 0.358 with the pi/6L correction) at 7%,
# not the glueball.  On L=12 the torelon is 1.8x lighter than the glueball, so it *is*
# the ground state by construction; no window or statistic can repair that.
# Requirement: sqrt(sigma)L > 3.55.  24a gives 3.89 -> torelon lifted above the glueball.
#
# Same geometry ratio (Lt = 2*Ls), basis, smearing and seed recipe as run23.sh so the
# 12^3 and 24^3 fits are directly comparable.  Chunked so a crash costs one chunk.
cd $HOME/massgap/lgt
mkdir -p runs25
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread OMP_PLACES=cores
for c in 1 2 3 4 5; do
  ./su2_v5 -Ls 24 -Lt 48 -beta 2.6 -therm 900 -ncfg 1000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 \
    -seed $((20261128 + 101*c)) \
    -out runs25/b2.6_L24_c${c}.bin > runs25/b2.6_L24_c${c}.log 2>&1
  touch runs25/chunk${c}.done
done
echo ALLDONE > runs25/DONE
