#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs2
run() {
  OMP_NUM_THREADS=5 ./su2_v2 -Ls $2 -Lt $3 -beta $1 -therm 800 \
     -ncfg $4 -nskip 10 -nlev 6 -nsmear 1 -nover 3 -lsmear 15 \
     -flow_every 20 -flow_tmax 3.0 -flow_eps 0.05 \
     -out runs2/b$1_L$2_$5.bin > runs2/b$1_L$2_$5.log 2>&1
}
run 2.3 12 16 12000 hi &
run 2.4 12 16 12000 hi &
run 2.5 12 16 12000 hi &
run 2.5 16 24 4000 vol &
wait
echo ALLDONE > runs2/DONE
