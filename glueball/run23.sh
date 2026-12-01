#!/bin/bash
# run23.sh -- beta=2.6 v5 basis on 12^3x24, 300,000 configs (20x runs22).
#
# Why: the four-point ladder and the window/plateau question both hinge on the
# beta=2.6 tail.  runs22 (45k) shows cosh m_eff flat at 0.495 over t=6..9 with
# 2-5% errors, then falling to 0.399 at t=10; a single plateau at 0.495 means
# m/sqrt(sigma)=3.05 and the t=4..6 window (3.46) is biased high, while a still
# falling curve would restore the window reading.  Distinguishing them needs the
# t=8..11 points at ~1.5% instead of 5-19%, i.e. ~7x the statistics.
#
# Same geometry, basis, thermalisation and seed recipe as runs21/runs22, new
# seed for an independent chain.  Final sample = 345k after merging with runs22.
#
# Cost: runs22 measured 0.246 s/cfg on this geometry at beta=2.6, so
# 300,000 * 0.246 = 73,800 s = 20.5 h, and 1.67 GB of output.
cd $HOME/massgap/lgt
mkdir -p runs23
export OMP_NUM_THREADS=20
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
./su2_v5 -Ls 12 -Lt 24 -beta 2.6 -therm 800 -ncfg 300000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241211 \
  -out runs23/b2.6_L12_v5_Lt24_300k.bin > runs23/b2.6_L12_v5_Lt24_300k.log 2>&1
echo ALLDONE > runs23/DONE
