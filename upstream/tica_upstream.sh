#!/usr/bin/env bash
# Local upstream processing: TICA download -> registration -> image
# subtraction -> HPCC-style products under $DATA_DIR (ref.fits, ref_epsf.fits,
# oXX/rms_list_tica, oXX/sliceNNNN/{dates,images.tar}). Run this before
# orbit_pipeline for the same sector/orbit.
#
# Usage:
#   bash upstream/tica_upstream.sh <sector> [cam|all] [ccd|all] [orbit|all]
#
# cam, ccd and orbit default to all, so "bash upstream/tica_upstream.sh 101"
# processes every cam/ccd/half-orbit of the sector.
#
# Examples:
#   bash upstream/tica_upstream.sh 40 3 1 o1a          # one CCD, one half-orbit
#   bash upstream/tica_upstream.sh 40 all all o1a      # whole focal plane, o1a
#   bash upstream/tica_upstream.sh 40                  # everything in sector 40
#   COMPRESS_Q=4 bash upstream/tica_upstream.sh 40 3 1 o1a   # fpack q=4 test tree
#   IMAGE_COMPRESS=lossless bash upstream/tica_upstream.sh ... # store images compressed
#
# IMAGE_COMPRESS (or --compress on run_sector_*.sh / redo_orbit.sh) sets how the
# difference images in images.tar are stored: off (default, plain FITS),
# lossless (bit-identical, ~15% smaller) or q<N> (fpack-style RICE quantized at
# noise/N: q16 ~80% smaller, adds 1.8% of the noise in quadrature, i.e. +0.02%).
# Slices already done keep their storage; readers handle both.
#   MAX_SLICES=3 bash upstream/tica_upstream.sh 40 3 1 o1a   # quick test
#   FORCE=1 ...                                             # redo finished slices
#
# Reruns skip finished slices (.done markers), except slices whose images.tar
# was deleted by an interrupted purge, which are processed again. The reference is built once per
# sector/CCD from REF_ORBIT (default: the first half-orbit, as in the MIT
# TESS-transients convention).
#
# Disk guard: before each half-orbit, the frames still to process (~18 MB of
# conv_ image each) plus MIN_FREE_GB (default 20) must fit in the free space on
# the DATA_DIR drive (and, on HPCC, within your Lustre quota), otherwise the run
# stops. A whole sector is ~70 GB per CCD at 10-min
# cadence and ~150 GB per CCD at 200-s cadence, so for all 16 CCDs run
# orbit_pipeline and clear finished orbits between upstream runs.

set -eo pipefail

if [[ $# -lt 1 || $# -gt 4 || ! "$1" =~ ^[0-9]+$ ]]; then
    echo "Usage: bash $0 <sector> [cam|all] [ccd|all] [orbit|all]   (defaults: all)"
    exit 1
fi

sector=$1
cam_arg=${2:-all}
ccd_arg=${3:-all}
orbit_arg=${4:-all}

if [[ "$orbit_arg" != "all" && ! "$orbit_arg" =~ ^o[0-9][ab]$ ]]; then
    echo "ERROR: orbit must look like o1a, o1b, o2a, o2b (or all)"
    exit 1
fi

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# setup_vars_hpcc.sh exports SETUP_VARS (and TESS_CODE_DIR); default: local.
source "${SETUP_VARS:-$script_dir/../setup_vars_local.sh}"
[[ -n "${TESS_CODE_DIR:-}" && -d "$TESS_CODE_DIR/upstream" ]] && script_dir="$TESS_CODE_DIR/upstream"

# Free space (GB) for a path: what df reports, further limited by the user's
# Lustre quota when lfs is available (df on Lustre shows the whole filesystem).
free_gb_for() {
    local path=$1 free_kb mount quota_kb
    free_kb=$(df -Pk "$path" | awk 'NR==2 {print $4}')
    if command -v lfs > /dev/null 2>&1; then
        mount=$(df -P "$path" | awk 'NR==2 {print $6}')
        # lfs quota -q: <fs> <used> <soft> <hard> ... in KB ('*' marks over quota)
        quota_kb=$(lfs quota -q -u "$USER" "$mount" 2>/dev/null | awk '
            {for (i = 1; i <= NF; i++) t[++n] = $i}
            END {for (i = 1; i <= n; i++) {
                     u = t[i]; gsub(/\*/, "", u)
                     if (u ~ /^[0-9]+$/) {
                         s = t[i + 1]; h = t[i + 2]; gsub(/\*/, "", s); gsub(/\*/, "", h)
                         lim = (s + 0 > 0) ? s : h
                         if (lim + 0 > 0) print lim - u
                         exit
                     }}}')
        if [[ -n "$quota_kb" ]] && (( quota_kb < free_kb )); then
            free_kb=$quota_kb
        fi
    fi
    echo $(( free_kb / 1024 / 1024 ))
}

# Never write into a data tree that belongs to someone else (e.g. a shared ISIS
# products directory left in DATA_DIR by another setup file). Local exFAT
# drives report root as the owner, so this check applies on HPCC only.
if [[ "${LOCAL_SLURM:-0}" != "1" ]]; then
    owner=$(stat -c %U "$DATA_DIR" 2>/dev/null || true)
    if [[ -n "$owner" && "$owner" != "$USER" ]]; then
        echo "ERROR: DATA_DIR=$DATA_DIR belongs to '$owner', not $USER. Refusing to write there."
        echo "       Source setup_vars_hpcc.sh (it sets DATA_DIR under TESS_SCRATCH) and resubmit."
        exit 1
    fi
fi

case "${IMAGE_COMPRESS:-off}" in
    off|none|0)       frame_mb=18 ;;
    lossless)         frame_mb=16 ;;
    q[0-9]*|q.[0-9]*) frame_mb=5 ;;
    *) echo "ERROR: IMAGE_COMPRESS must be off, lossless or q<N> (e.g. q16), not '$IMAGE_COMPRESS'"; exit 1 ;;
esac
# ISIS phot2 reads the loose FITS files untarred from images.tar and cannot
# read tile-compressed images.
if [[ $frame_mb -ne 18 && "${PHOT_BACKEND:-isis}" != "python" ]]; then
    echo "ERROR: IMAGE_COMPRESS=$IMAGE_COMPRESS needs PHOT_BACKEND=python (ISIS phot2 cannot read compressed images)"
    exit 1
fi

cams=$([[ "$cam_arg" == "all" ]] && echo 1 2 3 4 || echo "$cam_arg")
ccds=$([[ "$ccd_arg" == "all" ]] && echo 1 2 3 4 || echo "$ccd_arg")
sectoruse=$(printf "s%04d" "$sector")
timestamp=$(date +%Y%m%d_%H%M%S)
failures=0

echo "======================================================"
echo " Local TICA upstream processing"
echo " Sector : $sectoruse   cams: $cams   ccds: $ccds   orbit: $orbit_arg"
echo " DATA_DIR : $DATA_DIR"
echo " RAW_CACHE: $RAW_CACHE"
echo " Workers  : $NPROC   SUB_MODE=${SUB_MODE:-reference}   COMPRESS_Q=${COMPRESS_Q:-off}   IMAGE_COMPRESS=${IMAGE_COMPRESS:-off}"
echo "======================================================"

for cam in $cams; do
    for ccd in $ccds; do
        tag="${sectoruse}_cam${cam}-ccd${ccd}"
        log="$LOG_DIR/upstream_${tag}_${orbit_arg}_${timestamp}.log"
        echo ""
        echo "--- cam${cam}-ccd${ccd}  (log: $log)"

        if ! python "$script_dir/tica_manifest.py" --sector "$sector" --cam "$cam" --ccd "$ccd" 2>&1 | tee -a "$log"; then
            echo "WARNING: no TICA listing for cam${cam}-ccd${ccd}; skipping" | tee -a "$log"
            failures=$((failures + 1))
            continue
        fi
        manifest="$DATA_DIR/$sectoruse/cam${cam}-ccd${ccd}/manifest.tsv"

        mapfile -t orbits < <(awk 'NR>1 {print $4}' "$manifest" | sort -u)
        if [[ "$orbit_arg" != "all" ]]; then
            if [[ ! " ${orbits[*]} " =~ " $orbit_arg " ]]; then
                echo "WARNING: $orbit_arg not in manifest (have: ${orbits[*]}); skipping" | tee -a "$log"
                continue
            fi
            orbits=("$orbit_arg")
        fi

        ref_orbit=${REF_ORBIT:-$(awk 'NR>1 {print $4}' "$manifest" | sort -u | head -1)}
        if ! python "$script_dir/tica_make_ref.py" --sector "$sector" --cam "$cam" --ccd "$ccd" \
                --orbit "$ref_orbit" 2>&1 | tee -a "$log" \
            || ! python "$script_dir/tica_make_epsf.py" --sector "$sector" --cam "$cam" --ccd "$ccd" \
                2>&1 | tee -a "$log"; then
            echo "WARNING: reference/ePSF failed for cam${cam}-ccd${ccd}; skipping" | tee -a "$log"
            failures=$((failures + 1))
            continue
        fi

        for orbit in "${orbits[@]}"; do
            if [[ -e "$DATA_DIR/$sectoruse/cam${cam}-ccd${ccd}/$orbit/.purged" ]]; then
                echo "  $orbit: already processed by orbit_pipeline and purged; skipping" | tee -a "$log"
                continue
            fi
            mapfile -t slices < <(awk -v o="$orbit" 'NR>1 && $4==o {print $5}' "$manifest" | sort -u)
            if [[ -n "${MAX_SLICES:-}" ]]; then
                slices=("${slices[@]:0:$MAX_SLICES}")
            fi
            orbit_path="$DATA_DIR/$sectoruse/cam${cam}-ccd${ccd}/$orbit"

            # A purge that stopped partway (orbit_pipeline before 2026-12-13) can
            # leave slice_all/ next to the slice folders, and the slice*/dates
            # globs would then read every frame twice. The slice folders still
            # hold the originals, so move the merged copy aside (not deleted).
            if [[ -d "$orbit_path/slice_all" ]] && compgen -G "$orbit_path/slice[0-9]*" > /dev/null; then
                mv "$orbit_path/slice_all" "$orbit_path/stale_slice_all_$timestamp"
                echo "  $orbit: moved a leftover slice_all/ from an interrupted purge to stale_slice_all_$timestamp/" \
                    | tee -a "$log"
            fi

            # Disk guard: frames in unfinished slices x ~18 MB (less when
            # IMAGE_COMPRESS is set), plus a margin.
            # A slice marked done whose images.tar is gone is processed again.
            todo_frames=0
            while read -r sl n; do
                if [[ " ${slices[*]} " == *" $sl "* ]] \
                        && [[ ! -e "$orbit_path/$sl/.done" || ! -e "$orbit_path/$sl/images.tar" ]]; then
                    todo_frames=$((todo_frames + n))
                fi
            done < <(awk -v o="$orbit" 'NR>1 && $4==o {n[$5]++} END {for (s in n) print s, n[s]}' "$manifest")
            need_gb=$(( todo_frames * frame_mb / 1024 + ${MIN_FREE_GB:-20} ))
            free_gb=$(free_gb_for "$DATA_DIR")
            if (( todo_frames > 0 && free_gb < need_gb )); then
                echo "ERROR: $orbit needs ~${need_gb} GB ($todo_frames frames + ${MIN_FREE_GB:-20} GB margin)" \
                     "but only ${free_gb} GB is free on $DATA_DIR. Run orbit_pipeline on finished" \
                     "orbits and clear their slice tarballs, then rerun." | tee -a "$log"
                exit 1
            fi
            echo "  $orbit: ${#slices[@]} slices ($todo_frames frames to do, ~$((todo_frames * frame_mb / 1024)) GB;" \
                 "${free_gb} GB free) with $NPROC workers" | tee -a "$log"

            force_flag=$([[ "${FORCE:-0}" == "1" ]] && echo "--force" || true)
            printf '%s\n' "${slices[@]}" | xargs -P "$NPROC" -I{} bash -c '
                python "$0/tica_process_slice.py" --sector "$1" --cam "$2" --ccd "$3" \
                    --orbit "$4" --slice "{}" $5 || echo "FAILED: $4/{}"
            ' "$script_dir" "$sector" "$cam" "$ccd" "$orbit" "$force_flag" 2>&1 | tee -a "$log" | grep -E "Done|REDO|FAILED|SKIP|ERROR|Traceback" || true

            if ! python "$script_dir/tica_finalize_orbit.py" --sector "$sector" --cam "$cam" \
                    --ccd "$ccd" --orbit "$orbit" 2>&1 | tee -a "$log"; then
                failures=$((failures + 1))
            fi
        done
    done
done

echo ""
if [[ $failures -gt 0 ]]; then
    echo "Finished with $failures incomplete orbit(s); rerun the same command to retry missing slices."
    exit 1
fi
echo "Upstream products ready under $DATA_DIR/$sectoruse"
