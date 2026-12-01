#!/bin/bash
# run18c.sh -- resume after the power cut.
# beta=2.3 already has 34,500 good configs in b2.3_L12_v6.part1.bin (the file
# was truncated back to the last logged checkpoint), so only 10,500 are added
# in a second chain, part2, and lvl6.py merges the two like the beta=2.5 runs.
# beta=2.4 and 2.5 then run the full 45,000.
cd $HOME/massgap/lgt
mkdir -p runs18

if [ ! -f runs18/DONE_b2.3_L12_v6 ]; then
  echo "top-up beta=2.3 10500 $(date)"
  OMP_NUM_THREADS=20 ./su2_v6 -Ls 12 -Lt 16 -beta 2.3 -therm 800 -ncfg 10500 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed 20241129 \
    -out runs18/b2.3_L12_v6.part2.bin > runs18/b2.3_L12_v6.part2.log 2>&1
  [ -s runs18/b2.3_L12_v6.part2.bin ] && echo ALLDONE > runs18/DONE_b2.3_L12_v6
fi

i=1
for b in 2.4 2.5; do
  i=$((i+1))
  seed=$((20241123 + i))
  tag=b${b}_L12_v6
  if [ -f runs18/DONE_$tag ]; then echo "skip $tag"; continue; fi
  [ -s runs18/$tag.bin ] && mv runs18/$tag.bin runs18/$tag.bin.powercut.$(date +%s)
  echo "start $tag $(date)"
  OMP_NUM_THREADS=20 ./su2_v6 -Ls 12 -Lt 16 -beta $b -therm 800 -ncfg 45000 -nskip 10 \
    -nlev 6 -nsmear 1 -nover 3 -lsmear 6 -flow_every 0 -slabsw 1 -seed $seed \
    -out runs18/$tag.bin > runs18/$tag.log 2>&1
  [ -s runs18/$tag.bin ] && echo ALLDONE > runs18/DONE_$tag
done
echo ALLDONE > runs18/DONE
