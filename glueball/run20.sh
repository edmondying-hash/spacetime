#!/bin/bash
# run20.sh -- the missing cell of the basis x volume matrix at beta=2.6:
# v5 shapes (1x1, 2x2, 4x4) on 16^3x24, 20,000 configs, same box, same
# smearing levels (-nlev 6, top level = lv 5) and same skip as runs17's
# v6 16^3x24 point, so the only difference is the shape set.
#
# at beta=2.6, m/sqrt(sigma), window t=2..4:
#   v5 12^3 3.62 | v6 12^3 3.12 | v6 16^3 3.47 | v5 16^3 = this run
# 6x6 loops are 50% of the 12^3 box but 37% of 16^3, so this cell separates
# the constant -0.50 shape-set shift from the wrapped-loop artefact.
cd $HOME/massgap/lgt
mkdir -p runs20
export OMP_NUM_THREADS=20
export OMP_PROC_BIND=spread
export OMP_PLACES=cores
./su2_v5 -Ls 16 -Lt 24 -beta 2.6 -therm 800 -ncfg 20000 -nskip 10 \
  -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241207 \
  -out runs20/b2.6_L16_v5.bin > runs20/b2.6_L16_v5.log 2>&1
echo ALLDONE > runs20/DONE
