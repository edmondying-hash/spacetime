#!/bin/bash
# run22.sh -- beta=2.6 v5 basis on 12^3x24, 45,000 configs.
#
# Why: beta=2.6 is the only rung of the v5 a^2 ladder measured on 16^3 (20k,
# no plateau). That mismatch is what makes the t=2..4 / 3..5 fits fail
# (chi2/dof 90 / 27). This cell gives 2.6 the same box, LT, basis and
# statistics as the beta=2.5 point (runs21), so the four-point ladder is
# strictly like-for-like.
#
# Why 12^3 and not 16^3: v5 is box independent (12^3 -> 16^3 = +0.11 +- 0.07
# at t=2..4), so the volume question is already answered; it costs ~2.4x more
# (runs20: 0.695 s/cfg) and does not fix the ladder's confounder.
#
# Why Lt=24: same reason as runs21 -- at m a ~ 0.6 the LT=16 image is 55% of
# C at t=7. At Lt=24 it is 1.5e-5 at t=4 and 2.4e-4 at t=6.
#
# Cost: runs21 measured 0.247 s/cfg at beta=2.5 on this geometry; the beta
# factor from runs19/runs20 is ~1.19, so expect ~0.29 s/cfg -> ~3.7 h.
cd $HOME/massgap/lgt
mkdir -p runs22
export OMP_NUM_THREADS=20
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
./su2_v5 -Ls 12 -Lt 24 -beta 2.6 -therm 800 -ncfg 45000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241210 \
  -out runs22/b2.6_L12_v5_Lt24.bin > runs22/b2.6_L12_v5_Lt24.log 2>&1
echo ALLDONE > runs22/DONE
