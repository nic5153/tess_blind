#!/usr/bin/env bash
# Redo one half-orbit from its daily RMS images onward after the frame rules in
# upstream/tica_finalize_orbit.py change:
#   1. tica_finalize_orbit.py re-selects the frames for the RMS images
#   2. the orbit's old RMS images, source lists, candidate light curves and
#      saved results are moved aside (not deleted) to
#      sector<N>/replaced/<orbit>_<date>/
#   3. orbit_pipeline.sbatch reruns the orbit (RMS -> candidates -> light
#      curves -> plots -> results -> purge), submitted with sbatch on HPCC
#      (job id printed), run here locally.
#
# If orbit_pipeline already purged the orbit's difference images, add
# --redownload: the purged orbit folders (frame lists, slice metadata) are also
# moved aside, to sector<N>/replaced/<orbit>_<date>/upstream/, and upstream
# (download -> subtract against the existing reference) runs again before
# orbit_pipeline. The manifest, reference and PSF model are reused.
#
#   source setup_vars_hpcc.sh   (or setup_vars_local.sh)
#   bash redo_orbit.sh <sector> <orbit> --dry-run       # what the frame rules change
#   bash redo_orbit.sh <sector> <orbit>
#   bash redo_orbit.sh <sector> <orbit> --redownload [--after JOBID] [--compress MODE]
#
# --compress MODE (with --redownload): store the new difference images as off
# (default, plain FITS), lossless (bit-identical, ~15% smaller) or q<N>, e.g.
# q16 (~80% smaller, adds 1.8% of the noise in quadrature); sets IMAGE_COMPRESS.
#
# --after JOBID (HPCC): the jobs wait until that job has ended, e.g. the last
# orbit_pipeline of a sector that is still running, so that two orbits never
# run orbit_pipeline at the same time. UPSTREAM_PARALLEL (default 8) CCDs are
# downloaded at once.

set -eo pipefail

usage() {
    echo "Usage: bash $0 <sector> <orbit> [--dry-run] [--redownload] [--after JOBID] [--compress off|lossless|q<N>]"
}

args=()
dry_run=0
redownload=0
after=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --dry-run)    dry_run=1; shift ;;
        --redownload) redownload=1; shift ;;
        --after)      [[ $# -ge 2 ]] || { echo "ERROR: --after needs a job id"; exit 1; }
                      after=$2; shift 2 ;;
        --after=*)    after=${1#*=}; shift ;;
        --compress)   [[ $# -ge 2 ]] || { echo "ERROR: --compress needs off, lossless or q<N>"; exit 1; }
                      export IMAGE_COMPRESS=$2; shift 2 ;;
        --compress=*) export IMAGE_COMPRESS=${1#*=}; shift ;;
        -h|--help)    usage; exit 0 ;;
        -*)           echo "ERROR: unknown option $1"; usage; exit 1 ;;
        *)            args+=("$1"); shift ;;
    esac
done
if [[ ${#args[@]} -ne 2 ]]; then
    usage
    exit 1
fi
sector=${args[0]}
orbit=${args[1]}
if [[ ! "$sector" =~ ^[0-9]+$ || ! "$orbit" =~ ^o[0-9][ab]$ ]]; then
    echo "ERROR: sector must be a number and orbit look like o1a, o1b, o2a, o2b"
    exit 1
fi
if [[ -n "$after" && ! "$after" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --after takes a SLURM job id (a number)"
    exit 1
fi
if [[ ! "${IMAGE_COMPRESS:-off}" =~ ^(off|none|0|lossless|q[0-9]*\.?[0-9]+)$ ]]; then
    echo "ERROR: --compress takes off, lossless or q<N> such as q16 (got '$IMAGE_COMPRESS')"
    exit 1
fi
if [[ -z "${DATA_DIR:-}" || -z "${WORK_DIR:-}" || -z "${TESS_CODE_DIR:-}" ]]; then
    echo "ERROR: run 'source setup_vars_hpcc.sh' (or setup_vars_local.sh) first"
    exit 1
fi
# HPCC: never move or write anything outside your own data folders (a shell
# where the old ~/setup_vars.sh set DATA_DIR to a shared tree).
if [[ "${LOCAL_SLURM:-0}" != "1" ]]; then
    for pair in "$DATA_DIR:${TESS_SCRATCH:-}" "$WORK_DIR:${TESS_ROOT:-}"; do
        path=${pair%%:*}
        root=${pair#*:}
        if [[ -z "$root" || "$path" != "$root"/* ]]; then
            echo "ERROR: $path is outside ${root:-TESS_SCRATCH/TESS_ROOT}."
            echo "       Run 'source setup_vars_hpcc.sh' again (after any other setup file) and retry."
            exit 1
        fi
    done
    # Check --after before moving anything: sbatch refuses a dependency on a
    # job Slurm no longer remembers, and that would come after the moves.
    if [[ -n "$after" ]] && ! scontrol show job "$after" >/dev/null 2>&1; then
        echo "ERROR: Slurm does not know job $after (finished a while ago, or a typo)."
        echo "       If it is done, run again without --after. Nothing was moved."
        exit 1
    fi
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
        camccds+=("${cam}:${ccd}")
        [[ -e "$odir/.purged" ]] && purged+=("${cam}:${ccd}")
    done
done
if [[ ${#camccds[@]} -eq 0 ]]; then
    echo "ERROR: no $orbit directories under $base"
    exit 1
fi
if [[ ${#purged[@]} -gt 0 && $redownload -eq 0 ]]; then
    echo "ERROR: $orbit difference images already purged for ${#purged[@]} CCD(s)."
    echo "       Add --redownload to download and subtract its frames again."
    exit 1
fi
# Slices still marked done whose images.tar is gone (a purge that stopped
# partway, orbit_pipeline before 2026-12-13): the RMS images would silently
# lack those frames. Upstream (--redownload) processes exactly those slices again.
lost=()
for camccd in "${camccds[@]}"; do
    odir="$base/cam${camccd%%:*}-ccd${camccd##*:}/$orbit"
    [[ -e "$odir/.purged" ]] && continue
    n=0
    for d in "$odir"/slice[0-9]*/; do
        if [[ -e "$d.done" && ! -e "${d}images.tar" ]]; then
            n=$((n + 1))
        fi
    done
    if (( n > 0 )); then
        lost+=("cam${camccd%%:*}-ccd${camccd##*:}: $n slices")
    fi
done
if [[ ${#lost[@]} -gt 0 ]]; then
    echo "$orbit slices whose difference images were deleted by an interrupted purge:"
    printf '  %s\n' "${lost[@]}"
    if [[ $redownload -eq 0 ]]; then
        echo "ERROR: add --redownload; upstream downloads and subtracts just those slices again."
        exit 1
    fi
    echo "  (upstream will download and subtract them again)"
fi

echo "Frame selection for sector $sector $orbit (${#camccds[@]} CCDs):"
for camccd in "${camccds[@]}"; do
    python "$TESS_CODE_DIR/upstream/tica_finalize_orbit.py" --sector "$sector" \
        --cam "${camccd%%:*}" --ccd "${camccd##*:}" --orbit "$orbit" --dry-run
done
if [[ $dry_run -eq 1 ]]; then
    if [[ $redownload -eq 1 ]]; then
        echo ""
        echo "With --redownload: ${#purged[@]} purged $orbit folder(s) would be moved aside and upstream"
        echo "rerun for ${#camccds[@]} CCD(s)${after:+ after job $after}, then orbit_pipeline."
    fi
    echo "(dry run: nothing changed)"
    exit 0
fi

# This orbit's days for a CCD: its daily RMS images plus the frame dates.
orbit_days() {
    local cam=$1 ccd=$2
    {
        find "$sdir/cam${cam}_ccd${ccd}/$orbit" -maxdepth 1 -name 'rms_day_*.fits' -printf '%f\n' 2>/dev/null \
            | sed -E 's/rms_day_([0-9]+)\.fits/\1/'
        cat "$base/cam${cam}-ccd${ccd}/$orbit"/slice*/dates 2>/dev/null | awk 'NF >= 2 {print int($2)}'
    } | sort -u
}

# Which phot.data lists this orbit's candidates: the copy saved in
# results/<orbit>/ if the orbit finished, else the current one. Every light
# curve it names must be for one of this orbit's days. A list naming only
# other orbits' days is a stale copy (before 2026-12-13 a CCD whose source
# step failed kept the previous orbit's phot.data, and save_orbit_results.sh
# saved it under this orbit): its light curves belong to that other orbit and
# stay where they are. A list mixing both is refused.
photdata_for() {
    local cam=$1 ccd=$2
    local saved="$sdir/results/$orbit/phot.data.cam${cam}_ccd${ccd}"
    local current="$sdir/cam${cam}_ccd${ccd}/phot.data"
    local pf days n_in n_out
    if [[ -s "$saved" ]]; then
        pf=$saved
    elif [[ -s "$current" ]]; then
        pf=$current
    else
        return 0
    fi
    days=$(orbit_days "$cam" "$ccd")
    read -r n_in n_out < <(awk '{print $5}' "$pf" | sed -nE 's/.*_day_([0-9]+)_.*/\1/p' \
        | awk -v days="$days" 'BEGIN {n = split(days, d, "\n"); for (i = 1; i <= n; i++) ok[d[i]] = 1}
                               {if ($1 in ok) a++; else b++} END {print a + 0, b + 0}')
    if (( n_out == 0 )); then
        echo "$pf"
    elif (( n_in == 0 )); then
        echo "  NOTE: cam${cam}_ccd${ccd}: $pf lists only other orbits' candidates ($n_out light curves," >&2
        echo "        a stale copy); those light curves are left where they are." >&2
    else
        echo "ERROR: $pf lists $n_in candidates from $orbit and $n_out from other days; not touching its light curves" >&2
        return 1
    fi
}

# Light curves named in other orbits' saved candidate lists for this CCD. Two
# half-orbits sharing a day (e.g. 4240 in o1a and o1b) can give two candidates
# the same lc file name; such a file holds both orbits' rows.
other_orbit_lcs() {
    local cam=$1 ccd=$2 f
    for f in "$sdir"/results/*/phot.data.cam${cam}_ccd${ccd}; do
        [[ -e "$f" && "$f" != "$sdir/results/$orbit/"* ]] || continue
        awk '{print $5}' "$f"
    done
}

# Check every CCD before moving anything.
declare -A photdata
shared_total=0
for camccd in "${camccds[@]}"; do
    if ! pf=$(photdata_for "${camccd%%:*}" "${camccd##*:}"); then
        echo "Nothing was moved." >&2
        exit 1
    fi
    photdata[$camccd]=$pf
    [[ -n "$pf" ]] || continue
    shared=$(comm -12 <(awk '{print $5}' "$pf" | sort -u) \
                      <(other_orbit_lcs "${camccd%%:*}" "${camccd##*:}" | sort -u))
    if [[ -n "$shared" ]]; then
        n=$(wc -l <<< "$shared")
        echo "ERROR: cam${camccd%%:*}_ccd${camccd##*:}: $n light curve(s) also belong to another orbit:" >&2
        head -5 <<< "$shared" | sed 's/^/         /' >&2
        shared_total=$((shared_total + n))
    fi
done
if [[ $shared_total -gt 0 ]]; then
    echo "Nothing was moved. Those files mix two orbits' photometry; sort them out first." >&2
    exit 1
fi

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

if [[ $redownload -eq 1 ]]; then
    for camccd in "${purged[@]}"; do
        cam=${camccd%%:*}
        ccd=${camccd##*:}
        mkdir -p "$rep/upstream/cam${cam}-ccd${ccd}"
        mv "$base/cam${cam}-ccd${ccd}/$orbit" "$rep/upstream/cam${cam}-ccd${ccd}/$orbit"
    done
    echo "  ${#purged[@]} purged $orbit folder(s) (frame lists, slice metadata) moved to $rep/upstream/"

    echo ""
    if [[ "${LOCAL_SLURM:-0}" == "1" ]]; then
        [[ -n "$after" ]] && echo "(--after is for HPCC; running now)"
        for camccd in "${camccds[@]}"; do
            bash "$TESS_CODE_DIR/upstream/tica_upstream.sh" "$sector" "${camccd%%:*}" "${camccd##*:}" "$orbit"
        done
        (cd "$WORK_DIR" && bash "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
    else
        tasks=()
        for camccd in "${camccds[@]}"; do
            tasks+=($(( 4 * (${camccd%%:*} - 1) + ${camccd##*:} - 1 )))
        done
        array="$(IFS=,; echo "${tasks[*]}")%${UPSTREAM_PARALLEL:-8}"
        mkdir -p "$LOG_DIR"
        up=$(sbatch --parsable --array="$array" ${after:+--dependency=afterany:$after} \
            --output="$LOG_DIR/%x.o%A_%a" --error="$LOG_DIR/%x.e%A_%a" \
            "$TESS_CODE_DIR/upstream/tica_upstream.sbatch" "$sector" "$orbit") || up=""
        if [[ -z "$up" ]]; then
            echo "ERROR: sbatch refused the upstream job. The old $orbit products are already in"
            echo "       $rep; submit by hand (nothing else needs undoing):"
            echo "  ${IMAGE_COMPRESS:+IMAGE_COMPRESS=$IMAGE_COMPRESS }sbatch --array=$array --output=$LOG_DIR/%x.o%A_%a --error=$LOG_DIR/%x.e%A_%a $TESS_CODE_DIR/upstream/tica_upstream.sbatch $sector $orbit"
            echo "  then: sbatch --dependency=afterany:<that job id> --chdir=$WORK_DIR $TESS_CODE_DIR/orbit_pipeline.sbatch $sector $orbit"
            exit 1
        fi
        pipe=$(sbatch --parsable --dependency=afterany:"$up" --chdir="$WORK_DIR" \
            --output="$LOG_DIR/%x.o%j" --error="$LOG_DIR/%x.e%j" \
            "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
        echo "Submitted sector $sector $orbit: upstream job $up${after:+ (waits for job $after)} -> orbit_pipeline job $pipe"
        echo "  new difference images stored: IMAGE_COMPRESS=${IMAGE_COMPRESS:-off}"
        echo "  logs: $LOG_DIR/tica_upstream.o${up}_*  $LOG_DIR/orbit_tess_pipeline.o$pipe"
    fi
    exit 0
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
    job=$(sbatch --parsable ${after:+--dependency=afterany:$after} --chdir="$WORK_DIR" \
        --output="$LOG_DIR/%x.o%j" --error="$LOG_DIR/%x.e%j" \
        "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
    echo "Submitted orbit_pipeline for sector $sector $orbit: job $job${after:+ (waits for job $after)}"
    echo "  log: $LOG_DIR/orbit_tess_pipeline.o$job"
fi
