#!/bin/bash
cd $HOME/massgap/lgt
run() {
  OMP_NUM_THREADS=10 ./su2_v4 -Ls 20 -Lt 24 -beta $1 -therm 600 \
     -ncfg 3000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
     -lsmears 15,30 -flow_every 0 -slabsw 1 \
     -out runs5/b$1.bin > runs5/b$1.log 2>&1
}
run 2.5 & run 2.4 &
wait
echo ALLDONE > runs5/DONE
