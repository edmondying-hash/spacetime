#!/bin/bash
# run_3d_v6_ladder.sh -- 5-beta 3D-smeared SU(2) 0++ (A1++) & 2++ (E++, T2++) ladder (CUDA).
#
# Runs 5 matched-volume rungs across beta = 2.3, 2.4, 2.5, 2.6, 2.7 in fastest-to-slowest
# order using su2_v6_cuda_f32 (FP32 quaternion links + FP64 heatbath/reductions).
#
# Operators (NOPS = 90 = 6 smearing levels x 15 channels):
#   ch 0..2   : A1++ (0++ scalar, 1x1, 2x2, 4x4)
#   ch 3..8   : E++  (2++ tensor, 2 polarizations x {1x1, 2x2, 4x4})
#   ch 9..14  : T2++ (2++ tensor, 3 polarizations x {scale=1, scale=2} 6-link chairs)
# Plus 3D-smeared Wilson loops W(R, T) up to NW = 16 for self-consistent sigma*a^2.
#
# Resumable: skips any chunk whose chunk<c>.done marker already exists.
# Total: 46,000 configs (~7.5 hours total on NVIDIA GB10; rungs 1-4 finish in ~2.5 hours).

set -euo pipefail
cd "$HOME/massgap/lgt"

BIN="${SU2_BIN:-./su2_v6_cuda_f32}"
BASE="runs_3d_v6"
mkdir -p "$BASE"

log() {
    printf '[%s] %s\n' "$(date '+%Y-%m-%d %H:%M:%S')" "$*" | tee -a "$BASE/driver.log"
}

run_rung() {
    local tag="$1" beta="$2" Ls="$3" Lt="$4" nskip="$5" nover="$6" nsmear="$7" lsmears="$8" nchunks="$9" ncfg="${10}" seed_base="${11}"
    local dir="$BASE/$tag"
    mkdir -p "$dir"
    log "=== START rung $tag (beta=$beta, ${Ls}^3x${Lt}, nskip=$nskip, nover=$nover, nsmear=$nsmear, lsmears=$lsmears, ${nchunks}x${ncfg}, bin=$BIN) ==="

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
            -therm 1000 -ncfg "$ncfg" -nskip "$nskip" \
            -nlev 6 -nsmear "$nsmear" -alpha 0.6 -nover "$nover" \
            -lsmears "$lsmears" -flow_every 0 -slabsw 1 \
            -seed "$seed" -out "$outbin" > "$outlog" 2>&1
        touch "$dir/chunk${c}.done"
        log "  [$tag] finished chunk ${c}/${nchunks}: $(tail -n 1 "$outlog")"
    done

    echo "ALLDONE" > "$dir/DONE"
    log "=== DONE rung $tag ==="
}

log "Starting CUDA 3D-smeared SU(2) v6 (0++ & 2++) 5-beta production ladder (PID=$$, BIN=$BIN)"

# Rung 1: beta=2.3, a*sqrt(sigma)=0.369, L*sqrt(sigma)=5.90  (~8 min for 10,000 cfgs)
run_rung "b2.3_L16" 2.3 16 32 10 3 2  "6,12"  10 1000 20266100

# Rung 2: beta=2.4, a*sqrt(sigma)=0.266, L*sqrt(sigma)=5.32  (~18 min for 10,000 cfgs)
run_rung "b2.4_L20" 2.4 20 40 10 3 3  "12,24" 10 1000 20266200

# Rung 3: beta=2.5, a*sqrt(sigma)=0.187, L*sqrt(sigma)=4.48  (~38 min for 10,000 cfgs)
run_rung "b2.5_L24" 2.5 24 48 10 3 5  "16,32" 10 1000 20266300

# Rung 4: beta=2.6, a*sqrt(sigma)=0.133, L*sqrt(sigma)=4.25  (~85 min for 10,000 cfgs)
run_rung "b2.6_L32" 2.6 32 48 10 3 7  "20,40" 10 1000 20266400

# Rung 5: beta=2.7, a*sqrt(sigma)=0.0975, L*sqrt(sigma)=3.90 (~5 hrs for 6,000 cfgs; 2.6x larger 4-vol than b2.6)
run_rung "b2.7_L40" 2.7 40 64 10 4 10 "30,60"  6 1000 20266500

echo "ALLDONE" > "$BASE/ALLDONE"
log "ALL 5 RUNGS COMPLETE"
