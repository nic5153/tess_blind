#!/usr/bin/env bash
# Delete one half-orbit's difference images once its results are saved
# (download -> process -> delete). orbit_pipeline.sbatch runs this as its last
# step when PURGE_IMAGES=1. Run it by hand to finish a purge that stopped
# partway, from the directory holding sector<N>/ (WORK_DIR):
#
#   source setup_vars_hpcc.sh   (or setup_vars_local.sh)
#   cd $WORK_DIR
#   bash $TESS_CODE_DIR/purge_orbit_images.sh <sector> <orbit> --dry-run   # what it would do
#   bash $TESS_CODE_DIR/purge_orbit_images.sh <sector> <orbit> [--force]
#
# For each cam/ccd of the orbit, in this order, so that an interruption never
# leaves slices marked done without their images:
#   1. merge the slice metadata (dates, .quality, .stats.tsv) into slice_all/
#      and check that every frame made it
#   2. mark the orbit .purged (upstream and orbit_pipeline then skip it)
#   3. delete the slice tarballs (images.tar, ~18 MB per frame) and the
#      per-slice folders
# Kept: slice_all/, rms_list_tica, rms_excluded.txt, phot.data, the reference,
# and everything under sector<N>/. To rebuild a purged orbit:
# redo_orbit.sh <sector> <orbit> --redownload.
#
# A cam/ccd is left alone (and reported) when its results are not saved yet
# (sector<N>/results/<orbit>/phot.data.camC_ccdD, from save_orbit_results.sh),
# when not all of its slices were processed, or when another user owns it.
# Run by hand on HPCC it also refuses while a tica_upstream or
# orbit_tess_pipeline job is queued or running, since such a job may still need
# the images; --force skips that check when none of those jobs works on <orbit>.

# No -e: every step is checked, and one cam/ccd failing does not stop the others.
set -uo pipefail

usage() {
    echo "Usage: bash $0 <sector> <orbit> [--dry-run] [--force]"
    exit 1
}
[[ $# -ge 2 ]] || usage
sector=$1
orbit=$2
shift 2
dry_run=0
force=0
for arg in "$@"; do
    case $arg in
        --dry-run) dry_run=1 ;;
        --force) force=1 ;;
        *) usage ;;
    esac
done
[[ "$sector" =~ ^[0-9]+$ && "$orbit" =~ ^o[0-9][ab]$ ]] || usage

if [[ -z "${DATA_DIR:-}" ]]; then
    echo "ERROR: DATA_DIR is not set; source setup_vars_hpcc.sh (or setup_vars_local.sh) first"
    exit 1
fi
if [[ ! -d "sector${sector}" ]]; then
    echo "ERROR: no sector${sector}/ in $PWD; run this from WORK_DIR${WORK_DIR:+ ($WORK_DIR)}"
    exit 1
fi
base="$DATA_DIR/$(printf "s%04d" "$sector")"
results="sector${sector}/results/$orbit"

if [[ -z "${SLURM_JOB_ID:-}" && "${LOCAL_SLURM:-0}" != "1" && $force -eq 0 && $dry_run -eq 0 ]] \
        && command -v squeue >/dev/null 2>&1; then
    queued=$(squeue -h -u "$USER" -n tica_upstream,orbit_tess_pipeline -o "  %i %j %T" 2>/dev/null)
    if [[ -n "$queued" ]]; then
        echo "ERROR: these jobs are queued or running and may still need $orbit's images:"
        echo "$queued"
        echo "Wait until they end, or add --force if none of them works on $orbit."
        exit 1
    fi
fi

sum_gb() {
    awk '{s += $1} END {printf "%.0f", s / 1e9}'
}

# Merge the per-slice metadata into slice_all/ (written as .part, renamed once
# every file is complete and the frame counts agree).
merge_metadata() {
    local keep=$1
    shift
    local slices=("$@") n_dates n_qual n_stats f
    mkdir -p "$keep" || return 1
    cat "${slices[@]/%//dates}" > "$keep/dates.part" || return 1
    cat "${slices[@]/%//.quality}" > "$keep/.quality.part" || return 1
    { head -n 1 "${slices[0]}/.stats.tsv" && tail -q -n +2 "${slices[@]/%//.stats.tsv}"; } \
        > "$keep/.stats.tsv.part" || return 1
    n_dates=$(wc -l < "$keep/dates.part")
    n_qual=$(wc -l < "$keep/.quality.part")
    n_stats=$(( $(wc -l < "$keep/.stats.tsv.part") - 1 ))
    if (( n_dates == 0 || n_qual != n_dates || n_stats != n_dates )); then
        echo "    frame counts disagree: dates $n_dates, .quality $n_qual, .stats.tsv $n_stats"
        return 1
    fi
    for f in dates .quality .stats.tsv; do
        mv -f "$keep/$f.part" "$keep/$f" || return 1
    done
}

purge_ccd() {
    local cam=$1 ccd=$2
    local tag="cam${cam}_ccd${ccd}/$orbit"
    local odir="$base/cam${cam}-ccd${ccd}/$orbit"
    local manifest="$base/cam${cam}-ccd${ccd}/manifest.tsv"
    local slices=() n_img img_gb expected done_n left

    if [[ "${LOCAL_SLURM:-0}" != "1" && "$(stat -c %U "$odir" 2>/dev/null)" != "$USER" ]]; then
        echo "  $tag: not owned by $USER (shared data?); not purging"
        return 0
    fi
    mapfile -t slices < <(find "$odir" -mindepth 1 -maxdepth 1 -type d -name 'slice[0-9]*' | sort)
    n_img=$(find "$odir" -mindepth 2 -maxdepth 2 -name images.tar | wc -l)
    img_gb=$(find "$odir" -mindepth 2 -maxdepth 2 -name images.tar -printf '%s\n' | sum_gb)

    if [[ -e "$odir/.purged" ]]; then
        if [[ ${#slices[@]} -eq 0 ]]; then
            echo "  $tag: already purged"
            return 0
        fi
        # An earlier run merged slice_all/ and marked the orbit, then stopped.
        if (( dry_run )); then
            echo "  $tag: marked purged earlier; would delete its ${#slices[@]} remaining slice folders ($n_img tarballs, ~${img_gb} GB)"
            return 0
        fi
    else
        if [[ ! -e "$results/phot.data.cam${cam}_ccd${ccd}" ]]; then
            echo "  $tag: results not saved ($results/phot.data.cam${cam}_ccd${ccd} missing); not purging"
            return 1
        fi
        expected=$(awk -v o="$orbit" 'NR>1 && $4==o {print $5}' "$manifest" 2>/dev/null | sort -u | wc -l)
        done_n=$(find "$odir" -mindepth 2 -maxdepth 2 -name .done | wc -l)
        if (( expected == 0 || done_n < expected || ${#slices[@]} < expected )); then
            echo "  $tag: only $done_n of $expected slices processed; not purging"
            return 1
        fi
        if (( dry_run )); then
            echo "  $tag: would merge ${#slices[@]} slices' metadata into slice_all/, then delete $n_img slice tarballs (~${img_gb} GB)"
            return 0
        fi
        if ! merge_metadata "$odir/slice_all" "${slices[@]}"; then
            echo "  $tag: could not merge the slice metadata into slice_all/; nothing deleted"
            return 1
        fi
        if ! touch "$odir/.purged"; then
            echo "  $tag: could not write $odir/.purged; nothing deleted"
            return 1
        fi
    fi

    rm -f "${slices[@]/%//images.tar}"
    rm -rf "${slices[@]}"
    left=$(find "$odir" -mindepth 1 -maxdepth 1 -type d -name 'slice[0-9]*' | wc -l)
    if (( left > 0 )); then
        echo "  $tag: $left slice folders could not be deleted; run this again to finish"
        return 1
    fi
    echo "  $tag: deleted $n_img slice tarballs (~${img_gb} GB); slice metadata merged into slice_all/"
}

echo "Purging the difference images of sector $sector $orbit$( (( dry_run )) && echo " (dry run)")"
found=0
failed=0
for cam in 1 2 3 4; do
    for ccd in 1 2 3 4; do
        [[ -d "$base/cam${cam}-ccd${ccd}/$orbit" ]] || continue
        found=$((found + 1))
        purge_ccd "$cam" "$ccd" || failed=$((failed + 1))
    done
done

if (( found == 0 )); then
    echo "ERROR: no $orbit folders under $base"
    exit 1
fi
if (( failed > 0 )); then
    echo "$failed of $found cam/ccd(s) not purged; their images are kept (see above)."
    exit 1
fi
if (( dry_run )); then
    echo "(dry run: nothing changed)"
fi
