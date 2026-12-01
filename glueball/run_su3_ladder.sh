#!/bin/bash
# run_su3_ladder.sh -- 5-beta (+ FV check) 4D SU(3) pure-QCD ladder using su3_v2_cuda_f32.
#
# Uses su3_spectrum_v2.cu:
#   - 8 multi-scale strictly-3D levels: 4 APE levels (d=1) + recursive 3D Teper blocking (d=2, 4, 8)
#   - 0++ (A1++) & 2++ (E++, T2++) glueballs (squares, symmetrized 1x2 rects, 6-link chairs up to 16a)
#   - Variational 3D-blocked fundamental spatial torelon (Re/Im P_x, P_y, P_z) for Nambu-Goto sigma*a^2
#   - 3D-smeared Wilson loops W(R, T) up to NW = 16 as an independent static-potential cross-check
#   - Dedicated beta=6.00 finite-volume pair: 16^3x40 (L*sqrt(sigma)~3.50) vs 20^3x40 (L*sqrt(sigma)~4.38)
#
# Resumable: skips any chunk whose chunk<c>.done marker already exists.
# Total: 33,000 configs (~8 hours total on NVIDIA GB10).

set -euo pipefail
cd "$HOME/massgap/lgt"

BIN="${SU3_BIN:-./su3_v2_cuda_f32}"
BASE="runs_su3_v2"
mkdir -p "$BASE"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$BASE/driver.log"
}

run_rung() {
    local tag="$1" beta="$2" Ls="$3" Lt="$4" nskip="$5" nover="$6" nsmear="$7" lsmears="$8" nchunks="$9" ncfg="${10}" seed_base="${11}"
    local dir="$BASE/$tag"
    mkdir -p "$dir"
    log "=== START SU(3) v2 rung $tag (beta=$beta, ${Ls}^3x${Lt}, nskip=$nskip, nover=$nover, nlev=8, nsmear=$nsmear, lsmears=$lsmears, ${nchunks}x${ncfg}, bin=$BIN) ==="

    for c in $(seq 1 "$nchunks"); do
        if [[ -f "$dir/chunk${c}.done" ]]; then
            log "  [$tag] chunk $c already done, skipping"
            continue
        fi
        local seed=$((seed_base + 137 * c))
        local outbin="$dir/${tag}_c${c}.bin"
        local outlog="$dir/${tag}_c${c}.log"
        log "  [$tag] starting chunk ${c}/${nchunks} (seed=${seed}) -> ${outbin}"
        "$BIN" \
            -Ls "$Ls" -Lt "$Lt" -beta "$beta" \
            -therm 800 -ncfg "$ncfg" -nskip "$nskip" \
            -nlev 8 -nsmear "$nsmear" -alpha 0.6 -alpha_blk 0.5 -nover "$nover" \
            -lsmears "$lsmears" -seed "$seed" -out "$outbin" > "$outlog" 2>&1
        touch "$dir/chunk${c}.done"
        log "  [$tag] finished chunk ${c}/${nchunks}: $(tail -n 1 "$outlog")"
    done

    echo "ALLDONE" > "$dir/DONE"
    log "=== DONE SU(3) v2 rung $tag ==="
}

log "Starting CUDA 4D SU(3) v2 (Teper-blocked 0++/2++ & variational torelon) 5-beta + FV ladder (PID=$$, BIN=$BIN)"

# Rung 1: beta=5.70, a*sqrt(sigma)~0.388, L*sqrt(sigma)~6.21 (~21 min for 6,000 cfgs)
run_rung "b5.70_L16" 5.70 16 32 10 4 2 "6,12"  6 1000 31261100

# Rung 2: beta=5.85, a*sqrt(sigma)~0.283, L*sqrt(sigma)~4.53 (~22 min for 6,000 cfgs)
run_rung "b5.85_L16" 5.85 16 32 10 4 3 "10,20" 6 1000 31261200

# Finite-volume check at beta=6.00: L=16 (L*sqrt(sigma)~3.50, ~27 min for 6,000 cfgs)
run_rung "b6.00_L16" 6.00 16 40 10 4 4 "14,28" 6 1000 31261250

# Rung 3: beta=6.00, a*sqrt(sigma)~0.219, L*sqrt(sigma)~4.38 (~54 min for 6,000 cfgs)
run_rung "b6.00_L20" 6.00 20 40 10 4 4 "14,28" 6 1000 31261300

# Rung 4: beta=6.20, a*sqrt(sigma)~0.161, L*sqrt(sigma)~4.51 (~2.8 hrs for 5,000 cfgs)
run_rung "b6.20_L28" 6.20 28 48 10 4 5 "20,40" 5 1000 31261400

# Rung 5: beta=6.35, a*sqrt(sigma)~0.129, L*sqrt(sigma)~4.13 (~3.4 hrs for 4,000 cfgs)
run_rung "b6.35_L32" 6.35 32 48 10 4 6 "26,52" 4 1000 31261500

echo "ALLDONE" > "$BASE/ALLDONE"
log "ALL 6 SU(3) v2 RUNGS COMPLETE"
