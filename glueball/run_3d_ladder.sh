#!/bin/bash
# run_3d_ladder.sh -- Fixed 3D-smeared SU(2) continuum-extrapolation production ladder (CUDA).
#
# Runs 4 matched-volume rungs (sqrt(sigma)*L >= 4.25, 4D ditorelon >= 8*sqrt(sigma))
# across beta = 2.3, 2.4, 2.5, 2.6 in fastest-to-slowest order using su2_v5_cuda_f32
# (FP32 quaternion links + FP64 heatbath/reductions, validated against CPU FP64).
#
# 10 x 1000 = 10,000 configs per rung (40,000 total) in ~2 hours on NVIDIA GB10.
# Resumable: skips any chunk whose chunk<c>.done marker already exists.

set -euo pipefail
cd "$HOME/massgap/lgt"

BIN="${SU2_BIN:-./su2_v5_cuda_f32}"
BASE="runs_3d"
mkdir -p "$BASE"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$BASE/driver.log"
}

run_rung() {
    local tag="$1" beta="$2" Ls="$3" Lt="$4" nsmear="$5" lsmears="$6" nchunks="$7" ncfg="$8" seed_base="$9"
    local dir="$BASE/$tag"
    mkdir -p "$dir"
    log "=== START rung $tag (beta=$beta, ${Ls}^3x${Lt}, nsmear=$nsmear, lsmears=$lsmears, ${nchunks}x${ncfg}, bin=$BIN) ==="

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
            -therm 1000 -ncfg "$ncfg" -nskip 10 \
            -nlev 6 -nsmear "$nsmear" -alpha 0.6 -nover 3 \
            -lsmears "$lsmears" -flow_every 0 -slabsw 1 \
            -seed "$seed" -out "$outbin" > "$outlog" 2>&1
        touch "$dir/chunk${c}.done"
        log "  [$tag] finished chunk ${c}/${nchunks}: $(tail -n 1 "$outlog")"
    done

    echo "ALLDONE" > "$dir/DONE"
    log "=== DONE rung $tag ==="
}

log "Starting CUDA 3D-smeared SU(2) production ladder (PID=$$, BIN=$BIN)"

# Rung 1: beta=2.3, a*sqrt(sigma)=0.3687, L*sqrt(sigma)=5.90  (~4 min for 10,000 cfgs)
run_rung "b2.3_L16" 2.3 16 32 2 "6,12"  10 1000 20263100

# Rung 2: beta=2.4, a*sqrt(sigma)=0.2673, L*sqrt(sigma)=5.35  (~13 min for 10,000 cfgs)
run_rung "b2.4_L20" 2.4 20 40 3 "12,24" 10 1000 20263200

# Rung 3: beta=2.5, a*sqrt(sigma)=0.1860, L*sqrt(sigma)=4.46  (~30 min for 10,000 cfgs)
run_rung "b2.5_L24" 2.5 24 48 5 "16,32" 10 1000 20263300

# Rung 4: beta=2.6, a*sqrt(sigma)=0.1328, L*sqrt(sigma)=4.25  (~70 min for 10,000 cfgs)
run_rung "b2.6_L32" 2.6 32 48 7 "20,40" 10 1000 20263400

echo "ALLDONE" > "$BASE/ALLDONE"
log "ALL 4 RUNGS COMPLETE"
