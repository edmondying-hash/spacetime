#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs
run() {
  OMP_NUM_THREADS=5 ./su2_spectrum -Ls $2 -Lt $3 -beta $1 -therm 800 \
     -ncfg $4 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
     -out runs/b$1_L$2_$5.bin > runs/b$1_L$2_$5.log 2>&1
}
run 2.3 12 16 45000 hi &
run 2.4 12 16 45000 hi &
run 2.5 12 16 45000 hi &
run 2.5 16 24 12000 vol &
wait
echo ALLDONE > runs/DONE
