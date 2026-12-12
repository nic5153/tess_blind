#!/usr/bin/env bash
# Redo one half-orbit from its daily RMS images onward, using the difference
# images still on disk (before orbit_pipeline purged them). Use it after the
# frame rules in upstream/tica_finalize_orbit.py change:
#   1. tica_finalize_orbit.py re-selects the frames for the RMS images
#   2. the orbit's old RMS images, source lists, candidate light curves and
#      saved results are moved aside (not deleted) to
#      sector<N>/replaced/<orbit>_<date>/
#   3. orbit_pipeline.sbatch reruns the orbit (RMS -> candidates -> light
#      curves -> plots -> results -> purge), submitted with sbatch on HPCC
#      (job id printed), run here locally.
#
#   source setup_vars_hpcc.sh   (or setup_vars_local.sh)
#   bash redo_orbit.sh <sector> <orbit> --dry-run   # what the frame rules change
#   bash redo_orbit.sh <sector> <orbit>
#
# Refuses if any cam/ccd of the orbit was already purged (the difference images
# are gone; rerun upstream for it instead).

set -eo pipefail

if [[ $# -lt 2 || $# -gt 3 || ( $# -eq 3 && "$3" != "--dry-run" ) ]]; then
    echo "Usage: bash $0 <sector> <orbit> [--dry-run]"
    exit 1
fi
sector=$1
orbit=$2
dry_run=0
[[ "${3:-}" == "--dry-run" ]] && dry_run=1
if [[ ! "$orbit" =~ ^o[0-9][ab]$ ]]; then
    echo "ERROR: orbit must look like o1a, o1b, o2a, o2b"
    exit 1
fi
if [[ -z "${DATA_DIR:-}" || -z "${WORK_DIR:-}" || -z "${TESS_CODE_DIR:-}" ]]; then
    echo "ERROR: run 'source setup_vars_hpcc.sh' (or setup_vars_local.sh) first"
    exit 1
fi

base="$DATA_DIR/$(printf "s%04d" "$sector")"
sdir="$WORK_DIR/sector${sector}"
lcdir=lc

camccds=()
purged=()
for cam in 1 2 3 4; do
    for ccd in 1 2 3 4; do
        odir="$base/cam${cam}-ccd${ccd}/$orbit"
        [[ -d "$odir" ]] || continue
        if [[ -e "$odir/.purged" ]]; then
            purged+=("cam${cam}-ccd${ccd}")
        else
            camccds+=("${cam}:${ccd}")
        fi
    done
done
if [[ ${#purged[@]} -gt 0 ]]; then
    echo "ERROR: $orbit difference images already purged for: ${purged[*]}"
    echo "       Rerun upstream for this orbit instead (it re-downloads the frames)."
    exit 1
fi
if [[ ${#camccds[@]} -eq 0 ]]; then
    echo "ERROR: no $orbit directories under $base"
    exit 1
fi

echo "Frame selection for sector $sector $orbit (${#camccds[@]} CCDs):"
for camccd in "${camccds[@]}"; do
    python "$TESS_CODE_DIR/upstream/tica_finalize_orbit.py" --sector "$sector" \
        --cam "${camccd%%:*}" --ccd "${camccd##*:}" --orbit "$orbit" --dry-run
done
if [[ $dry_run -eq 1 ]]; then
    echo "(dry run: nothing changed)"
    exit 0
fi

# Which phot.data lists this orbit's candidates: the copy saved in
# results/<orbit>/ if the orbit finished, else the current one, provided every
# light curve it names is for one of this orbit's days.
photdata_for() {
    local cam=$1 ccd=$2
    local saved="$sdir/results/$orbit/phot.data.cam${cam}_ccd${ccd}"
    local current="$sdir/cam${cam}_ccd${ccd}/phot.data"
    if [[ -s "$saved" ]]; then
        echo "$saved"
        return
    fi
    [[ -s "$current" ]] || return 0
    local days
    days=$(find "$sdir/cam${cam}_ccd${ccd}/$orbit" -maxdepth 1 -name 'rms_day_*.fits' -printf '%f\n' 2>/dev/null \
        | sed -E 's/rms_day_([0-9]+)\.fits/\1/' | sort -u)
    if awk '{print $5}' "$current" | sed -nE 's/.*_day_([0-9]+)_.*/\1/p' | sort -u \
        | grep -vxF -f <(printf '%s\n' "$days") > /dev/null; then
        echo "ERROR: $current lists candidates from days outside $orbit; not touching its light curves" >&2
        return 1
    fi
    echo "$current"
}

# Check every CCD before moving anything.
declare -A photdata
for camccd in "${camccds[@]}"; do
    photdata[$camccd]=$(photdata_for "${camccd%%:*}" "${camccd##*:}")
done

stamp=$(date +%Y%m%d_%H%M%S)
rep="$sdir/replaced/${orbit}_${stamp}"
echo ""
echo "Moving old $orbit products to $rep"
for camccd in "${camccds[@]}"; do
    cam=${camccd%%:*}
    ccd=${camccd##*:}
    camdir="$sdir/cam${cam}_ccd${ccd}"
    dest="$rep/cam${cam}_ccd${ccd}"
    pf=${photdata[$camccd]}
    mkdir -p "$dest/$lcdir" "$dest/bkg_phot/$lcdir"
    nlc=0
    if [[ -n "$pf" ]]; then
        cp -p "$pf" "$dest/phot.data"
        while read -r lcfile; do
            [[ -n "$lcfile" ]] || continue
            for f in "$camdir/$lcfile" "$camdir/bkg_phot/$lcfile"; do
                if [[ -e "$f" ]]; then
                    mv "$f" "$dest/${f#"$camdir"/}"
                fi
            done
            nlc=$((nlc + 1))
        done < <(awk '{print $5}' "$pf")
    fi
    if [[ -d "$camdir/$orbit" ]]; then
        mv "$camdir/$orbit" "$dest/$orbit"
    fi
    echo "  cam${cam}_ccd${ccd}: RMS images/source lists and $nlc candidate light curves moved"
done
if [[ -d "$sdir/results/$orbit" ]]; then
    mv "$sdir/results/$orbit" "$rep/results_$orbit"
    echo "  results/$orbit moved"
fi

echo ""
echo "Applying the frame rules:"
for camccd in "${camccds[@]}"; do
    out=$(python "$TESS_CODE_DIR/upstream/tica_finalize_orbit.py" --sector "$sector" \
        --cam "${camccd%%:*}" --ccd "${camccd##*:}" --orbit "$orbit")
    echo "  ${out%%$'\n'*}"
done

echo ""
if [[ "${LOCAL_SLURM:-0}" == "1" ]]; then
    (cd "$WORK_DIR" && bash "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
else
    mkdir -p "$LOG_DIR"
    job=$(sbatch --parsable --chdir="$WORK_DIR" --output="$LOG_DIR/%x.o%j" --error="$LOG_DIR/%x.e%j" \
        "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
    echo "Submitted orbit_pipeline for sector $sector $orbit: job $job"
    echo "  log: $LOG_DIR/orbit_tess_pipeline.o$job"
fi
