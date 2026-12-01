#!/bin/bash
# run21.sh -- beta=2.5 v5 basis on 12^3x24, 45,000 configs.
#
# Why Lt=24: split25.py/split25b.py showed the beta=2.5 tail collapse is the
# temporal image, not statistics (m_eff(t=8) = -m_eff(t=7) exactly, LT/2=8).
# With m a ~ 0.6 the image is 9% of C at t=4 and 55% at t=7, so LT=16 has no
# clean window. LT=24 puts the image at 1.5% at t=5, matching the beta=2.6
# 16^3x24 points that were never contaminated.
#
# Why this cell: it is the one beta=2.5 point of the ladder; v5 is box
# independent (12^3 -> 16^3 shifts it +0.11 +- 0.07), so L=12 is enough and
# 4x4 is only 1/3 of the box (v6's 6x6 would wrap at half the box).
#
# Cost: runs16 measured 0.247 s/cfg at Lt=16, so ~0.37 s/cfg here -> ~4.6 h.
cd $HOME/massgap/lgt
mkdir -p runs21
export OMP_NUM_THREADS=20
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
./su2_v5 -Ls 12 -Lt 24 -beta 2.5 -therm 800 -ncfg 45000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241209 \
  -out runs21/b2.5_L12_v5_Lt24.bin > runs21/b2.5_L12_v5_Lt24.log 2>&1
echo ALLDONE > runs21/DONE
