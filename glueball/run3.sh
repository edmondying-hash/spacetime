#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs3
run() {
  OMP_NUM_THREADS=6 ./su2_v3 -Ls 12 -Lt 16 -beta $1 -therm 800 \
     -ncfg 5000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
     -lsmears 4,15,30 -flow_every 0 \
     -out runs3/b$1.bin > runs3/b$1.log 2>&1
}
run 2.3 &
run 2.4 &
wait
run 2.5 &
wait
echo ALLDONE > runs3/DONE
