#!/bin/bash
cd $HOME/massgap/lgt
mkdir -p runs4
run() {
  OMP_NUM_THREADS=6 ./su2_v4 -Ls 12 -Lt 16 -beta $1 -therm 800 \
     -ncfg 8000 -nskip 10 -nlev 6 -nsmear 1 -nover 3 \
     -lsmears 15,30 -flow_every 0 -slabsw 1 \
     -out runs4/b$1.bin > runs4/b$1.log 2>&1
}
run 2.3 & run 2.4 & run 2.5 &
wait
echo ALLDONE > runs4/DONE
