#!/usr/bin/env bash

#SBATCH --job-name=orbit_tess_pipeline
#SBATCH --output=%x.o%j
#SBATCH --error=%x.e%j
#SBATCH --partition=nocona
#SBATCH --nodes=1
#SBATCH --cpus-per-task=1
#SBATCH --ntasks=1
#SBATCH --time=08:00:00

set -eo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: sbatch $0 <sector> [orbit|all] [lcdir]   (orbit defaults to all)"
    echo "Example: sbatch $0 105 o1a lc"
    exit 1
fi

sector=$1
orbit=${2:-all}
lcdir=${3:-lc}

if [[ "$orbit" != "all" && ! "$orbit" =~ ^o[0-9][ab]$ ]]; then
    echo "ERROR: orbit must look like o1a, o1b, o2a, o2b (or all)"
    exit 1
fi

if [[ -n "${TESS_CODE_DIR:-}" && -f "${TESS_CODE_DIR}/do_photutils_extract.py" ]]; then
    script_dir="$TESS_CODE_DIR"
elif [[ -n "${SLURM_SUBMIT_DIR:-}" && -f "${SLURM_SUBMIT_DIR}/do_photutils_extract.py" ]]; then
    script_dir="$SLURM_SUBMIT_DIR"
else
    script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
fi

source "${SETUP_VARS:-/home/${USER}/setup_vars.sh}"
logdir="${LOG_DIR:-/lustre/work/nimcclur/tess_blind_data/photometry/logs}"
mkdir -p "$logdir"

sectoruse=$(printf "s%04d" "$sector")
dtarget_base="${DATA_DIR}/${sectoruse}"
DO_PHOT_ARRAY=${DO_PHOT_ARRAY:-0-11%12}
COPY_PHOT_ARRAY=${COPY_PHOT_ARRAY:-0-5%6}
ANALYSIS_CPUS=${ANALYSIS_CPUS:-4}
RUN_MULTIPLE_EXPORT=${RUN_MULTIPLE_EXPORT:-1}
RUN_CATALOG_ENRICHMENT=${RUN_CATALOG_ENRICHMENT:-0}
CATALOG_SLEEP=${CATALOG_SLEEP:-0.4}
CATALOG_LIMIT=${CATALOG_LIMIT:-}
MULTIPLE_CSV=${MULTIPLE_CSV:-multiple_candidates.csv}
MULTIPLE_HTML=${MULTIPLE_HTML:-multiple_candidates.html}
MULTIPLE_ENRICHED_CSV=${MULTIPLE_ENRICHED_CSV:-multiple_candidates_enriched.csv}

# No orbit given (or "all"): run every half-orbit present under DATA_DIR, in
# order. Locally (LOCAL_SLURM=1) they run one after another in this shell; on
# HPCC each orbit is submitted as its own job, chained with afterany, so each
# keeps the per-orbit time limit.
if [[ "$orbit" == "all" ]]; then
    mapfile -t all_orbits < <(find "$dtarget_base" -mindepth 2 -maxdepth 2 -type d -name 'o[0-9][ab]' \
        -printf '%f\n' 2>/dev/null | sort -u)
    if [[ ${#all_orbits[@]} -eq 0 ]]; then
        echo "ERROR: no orbit directories found under $dtarget_base/cam*-ccd*/"
        exit 1
    fi
    echo "Running all orbits for $sectoruse: ${all_orbits[*]}"
    if [[ "${LOCAL_SLURM:-0}" == "1" ]]; then
        for o in "${all_orbits[@]}"; do
            bash "${BASH_SOURCE[0]}" "$sector" "$o" "$lcdir" || echo "WARNING: orbit $o did not finish cleanly"
        done
    else
        prev=""
        for o in "${all_orbits[@]}"; do
            job=$(sbatch --parsable ${prev:+--dependency=afterany:$prev} \
                "$script_dir/orbit_pipeline.sbatch" "$sector" "$o" "$lcdir")
            echo "  submitted $o: job $job"
            prev=$job
        done
    fi
    exit 0
fi

wait_for_jobs() {
    local label=$1
    shift
    local jobs=("$@")

    if [[ ${#jobs[@]} -eq 0 ]]; then
        echo "No jobs to wait for: $label"
        return 0
    fi

    echo "Waiting for $label: ${jobs[*]}"
    while true; do
        local running=0
        for job in "${jobs[@]}"; do
            if squeue -h -j "$job" 2>/dev/null | grep -q .; then
                running=1
                break
            fi
        done
        [[ "$running" -eq 0 ]] && break
        sleep 60
    done
    echo "Finished waiting for $label"
}

clean_lc_contents() {
    local dir=$1
    if [[ ! -d "$dir" ]]; then
        return 0
    fi
    if ! find "$dir" -mindepth 1 -maxdepth 1 -exec rm -rf -- {} +; then
        echo "ERROR: could not fully remove contents of $dir" >&2
        return 1
    fi
    if [[ -n "$(find "$dir" -mindepth 1 -maxdepth 1 -print -quit)" ]]; then
        echo "ERROR: contents remain in $dir after cleanup" >&2
        return 1
    fi
}

echo "======================================================"
echo " Incremental TESS blind orbit pipeline"
echo " Sector : $sectoruse"
echo " Orbit  : $orbit"
echo " lcdir  : $lcdir"
echo " CWD    : $(pwd)"
echo " Data   : $dtarget_base"
echo " Scripts: $script_dir"
echo " Logs   : $logdir"
echo " do_phot array : $DO_PHOT_ARRAY"
echo " copy_phot array: $COPY_PHOT_ARRAY"
echo " Analysis CPUs : $ANALYSIS_CPUS"
echo " Multiple export: $RUN_MULTIPLE_EXPORT"
echo " Catalog enrich : $RUN_CATALOG_ENRICHMENT"
echo "======================================================"

if [[ ! -d "$dtarget_base" ]]; then
    echo "ERROR: sector data directory not found: $dtarget_base"
    exit 1
fi

mkdir -p "sector${sector}"
cp "$script_dir/do_photutils_extract.py" "sector${sector}/do_photutils_extract.py"
cp "$script_dir/rms_source.py" "sector${sector}/rms_source.py"

available_camccds=()
purged_camccds=0
for cam in {1..4}; do
    for ccd in {1..4}; do
        if [[ -e "$dtarget_base/cam${cam}-ccd${ccd}/$orbit/.purged" ]]; then
            echo "Skipping cam${cam}_ccd${ccd}/$orbit: already processed (difference images purged)"
            purged_camccds=$((purged_camccds + 1))
        elif [[ -d "$dtarget_base/cam${cam}-ccd${ccd}/$orbit" ]]; then
            mkdir -p "sector${sector}/cam${cam}_ccd${ccd}/$orbit"
            available_camccds+=("${cam}:${ccd}")
        else
            echo "Skipping missing cam${cam}_ccd${ccd}/$orbit"
        fi
    done
done

if [[ ${#available_camccds[@]} -eq 0 ]]; then
    if [[ $purged_camccds -gt 0 ]]; then
        echo "Nothing to do: every cam/ccd for $sectoruse $orbit was already processed."
        exit 0
    fi
    echo "ERROR: no cam/ccd directories found for $sectoruse $orbit"
    exit 1
fi

echo ""
echo "[1/5] Generating/updating daily RMS files for available cam/ccd directories..."
rms_jobs=()
for camccd in "${available_camccds[@]}"; do
    cam=${camccd%%:*}
    ccd=${camccd##*:}
    rms_job=$(sbatch --parsable --output="${logdir}/%x.o%j" --error="${logdir}/%x.e%j" \
        "$script_dir/make_rms_sbatch.sh" "$sector" "$cam" "$ccd" "$orbit")
    echo "  daily_rms cam${cam}_ccd${ccd}: $rms_job"
    rms_jobs+=("$rms_job")
done
wait_for_jobs "daily RMS generation" "${rms_jobs[@]}"

echo ""
echo "[2/5] Refreshing source lists from $orbit RMS catalogs..."
source_jobs=()
for camccd in "${available_camccds[@]}"; do
    cam=${camccd%%:*}
    ccd=${camccd##*:}
    source_job=$(sbatch --parsable --array=0-0 --output="${logdir}/%x.o%A_%a" --error="${logdir}/%x.e%A_%a" \
        "$script_dir/source.sbatch" "$sector" "$cam" "$ccd" "$orbit")
    echo "  source cam${cam}_ccd${ccd}: $source_job"
    source_jobs+=("$source_job")
done
wait_for_jobs "source extraction" "${source_jobs[@]}"

echo ""
echo "[3/5] Running photometry only for $orbit, using cumulative phot.data files..."
copy_jobs=()
do_jobs=()
for camccd in "${available_camccds[@]}"; do
    cam=${camccd%%:*}
    ccd=${camccd##*:}
    local_camccd="sector${sector}/cam${cam}_ccd${ccd}"
    orbit_dir="$dtarget_base/cam${cam}-ccd${ccd}/$orbit"

    if [[ ! -s "$local_camccd/phot.data" ]]; then
        echo "  WARNING: missing/empty $local_camccd/phot.data; skipping cam${cam}_ccd${ccd}"
        continue
    fi

    echo "  Preparing cam${cam}_ccd${ccd} $orbit"
    cp "$local_camccd/phot.data" "$orbit_dir/phot.data"

    # Clear only this orbit's per-slice temporary LC products before rerunning
    # it, unless resuming (PHOT_RESUME=1: keep slices whose photometry is
    # complete, measure only the missing ones, then merge).
    if [[ "${PHOT_RESUME:-0}" != "1" ]]; then
        for slice_dir in "$orbit_dir"/slice*; do
            [[ -d "$slice_dir" ]] || continue
            clean_lc_contents "$slice_dir/$lcdir"
            clean_lc_contents "$slice_dir/bkg_phot/$lcdir"
        done
    fi

    do_job=$(sbatch \
        --parsable \
        --array="$DO_PHOT_ARRAY" \
        --time="${DO_PHOT_TIME:-0-04:00:00}" \
        --output="${logdir}/%x.o%A_%a" \
        --error="${logdir}/%x.e%A_%a" \
        "$script_dir/do_phot_em2.sbatch" \
        "$sector" "$cam" "$ccd" "$orbit" "$lcdir")
    echo "    do_phot cam${cam}_ccd${ccd}: $do_job"

    copy_job=$(sbatch \
        --parsable \
        --array="$COPY_PHOT_ARRAY" \
        --time="${COPY_PHOT_TIME:-0-04:00:00}" \
        --output="${logdir}/%x.o%A_%a" \
        --error="${logdir}/%x.e%A_%a" \
        --dependency=afterany:"$do_job" \
        "$script_dir/copy_phot_em2.sbatch" \
        "$sector" "$cam" "$ccd" "$orbit" "$lcdir")
    echo "    copy_phot cam${cam}_ccd${ccd}: $copy_job"

    do_jobs+=("$do_job")
    copy_jobs+=("$copy_job")
done

if [[ ${#copy_jobs[@]} -eq 0 ]]; then
    echo "ERROR: no photometry jobs were submitted"
    exit 1
fi
wait_for_jobs "copy_phot" "${copy_jobs[@]}"

echo ""
echo "[4/5] Sorting/deduplicating aggregate raw LC files and purging $orbit slice LC products..."
for camccd in "${available_camccds[@]}"; do
    cam=${camccd%%:*}
    ccd=${camccd##*:}
    outbase="sector${sector}/cam${cam}_ccd${ccd}"
    [[ -d "$outbase/$lcdir" ]] || continue

    find "$outbase/$lcdir" -maxdepth 1 -type f -name 'lc_*.txt' ! -name '*_cleaned' ! -name '*.tmp' -print0 \
        | while IFS= read -r -d '' lcfile; do
            sort -nuk1 "$lcfile" > "${lcfile}.tmp" && mv "${lcfile}.tmp" "$lcfile"
            bkgfile="$outbase/bkg_phot/$lcdir/$(basename "$lcfile")"
            if [[ -f "$bkgfile" ]]; then
                sort -nuk1 "$bkgfile" > "${bkgfile}.tmp" && mv "${bkgfile}.tmp" "$bkgfile"
            fi
        done

    orbit_dir="$dtarget_base/cam${cam}-ccd${ccd}/$orbit"
    for slice_dir in "$orbit_dir"/slice*; do
        [[ -d "$slice_dir" ]] || continue
        clean_lc_contents "$slice_dir/$lcdir"
        clean_lc_contents "$slice_dir/bkg_phot/$lcdir"
    done
done

echo ""
echo "[5/6] Running $orbit analysis/plot generation..."
analysis_job=$(sbatch --parsable --cpus-per-task="$ANALYSIS_CPUS" --output="${logdir}/%x.o%j" \
    --error="${logdir}/%x.e%j" "$script_dir/analysis.sbatch" "$sector" "$orbit")
echo "  analysis job ID: $analysis_job"
wait_for_jobs "analysis" "$analysis_job"

echo ""
echo "[6/6] Exporting multiple-candidate CSV/HTML products..."
if [[ "$RUN_MULTIPLE_EXPORT" == "1" ]]; then
    if python "$script_dir/export_multiple_candidates.py" \
        --root "." \
        --outfile "$MULTIPLE_CSV" \
        --html "$MULTIPLE_HTML" \
        --enriched-csv "$MULTIPLE_ENRICHED_CSV"; then
        echo "  Wrote base multiple-candidate products."
    else
        echo "WARNING: export_multiple_candidates.py failed; continuing." >&2
    fi

    if [[ "$RUN_CATALOG_ENRICHMENT" == "1" && -s "$MULTIPLE_CSV" ]]; then
        enrich_args=("$MULTIPLE_CSV" --output "$MULTIPLE_ENRICHED_CSV" --sleep "$CATALOG_SLEEP")
        if [[ -n "$CATALOG_LIMIT" ]]; then
            enrich_args+=(--limit "$CATALOG_LIMIT")
        fi

        if python "$script_dir/enrich_multiple_candidates.py" "${enrich_args[@]}"; then
            python "$script_dir/export_multiple_candidates.py" \
                --root "." \
                --outfile "$MULTIPLE_CSV" \
                --html "$MULTIPLE_HTML" \
                --enriched-csv "$MULTIPLE_ENRICHED_CSV" \
                || echo "WARNING: enriched HTML refresh failed; continuing." >&2
        else
            echo "WARNING: enrich_multiple_candidates.py failed; base CSV/HTML remain available." >&2
        fi
    else
        echo "  Catalog enrichment skipped."
    fi
else
    echo "  Multiple-candidate export skipped."
fi

# Keep this orbit's plots, candidate lists and exports: the next orbit's
# analysis rebuilds sector*/{single,multiple,flag} and phot.data from scratch.
bash "$script_dir/save_orbit_results.sh" "$sector" "$orbit"

# Download-process-delete (local runs): once this orbit is analysed, the
# difference-image tarballs (~18 MB per frame) are no longer needed. With
# PURGE_IMAGES=1 (default in both setup_vars files) delete them, merge the slice
# metadata into slice_all/, and mark the orbit .purged so later runs skip it.
# dates, .quality/.stats.tsv (merged), rms_list_tica, the reference, and
# everything under sector*/ are kept. To rebuild an orbit: delete its .purged
# file and slice_all/ and rerun upstream.
if [[ "${PURGE_IMAGES:-0}" == "1" ]]; then
    echo ""
    echo "[purge] Deleting $orbit difference-image tarballs (PURGE_IMAGES=1)..."
    for camccd in "${available_camccds[@]}"; do
        cam=${camccd%%:*}
        ccd=${camccd##*:}
        orbit_dir="$dtarget_base/cam${cam}-ccd${ccd}/$orbit"
        if [[ "${LOCAL_SLURM:-0}" != "1" && "$(stat -c %U "$orbit_dir" 2>/dev/null)" != "$USER" ]]; then
            echo "  cam${cam}_ccd${ccd}/$orbit: not owned by $USER (shared data?); not purging"
            continue
        fi
        manifest="$dtarget_base/cam${cam}-ccd${ccd}/manifest.tsv"
        if [[ -f "$manifest" ]]; then
            expected=$(awk -v o="$orbit" 'NR>1 && $4==o {print $5}' "$manifest" | sort -u | wc -l)
            finished=$(find "$orbit_dir" -mindepth 2 -maxdepth 2 -name .done | wc -l)
            if (( finished < expected )); then
                echo "  cam${cam}_ccd${ccd}/$orbit: only $finished of $expected slices processed; not purging"
                continue
            fi
        fi
        before=$(df -Pk "$orbit_dir" | awk 'NR==2 {print $4}')
        rm -f "$orbit_dir"/slice*/images.tar
        # Each slice still holds ~8 small files/dirs (dates, .quality, .stats.tsv,
        # .done, lc dirs): ~200k inodes per sector. Merge the metadata into one
        # slice_all/ (still matched by the slice*/dates globs) and drop the rest.
        keep="$orbit_dir/slice_all"
        mkdir -p "$keep"
        cat "$orbit_dir"/slice[0-9]*/dates > "$keep/dates" 2>/dev/null || true
        cat "$orbit_dir"/slice[0-9]*/.quality > "$keep/.quality" 2>/dev/null || true
        first_stats=$(ls "$orbit_dir"/slice[0-9]*/.stats.tsv 2>/dev/null | head -1)
        if [[ -n "$first_stats" ]]; then
            { head -1 "$first_stats"; tail -q -n +2 "$orbit_dir"/slice[0-9]*/.stats.tsv; } > "$keep/.stats.tsv"
        fi
        rm -rf "$orbit_dir"/slice[0-9]*
        touch "$orbit_dir/.purged"
        after=$(df -Pk "$orbit_dir" | awk 'NR==2 {print $4}')
        echo "  cam${cam}_ccd${ccd}/$orbit: freed ~$(( (after - before) / 1024 / 1024 )) GB; slice metadata merged into slice_all/"
    done
fi

# HPCC keeps DATA_DIR on scratch, which deletes old files when Lustre fills up.
# Copy the small upstream products that analysis and reruns need (reference,
# PSFs, frame lists, slice metadata; ~40 MB per CCD) next to the results, in
# the same layout: sector<N>/upstream/camC-ccdD/... reanalyze_orbit.sh copies
# back whatever scratch has lost.
if [[ "${ARCHIVE_UPSTREAM:-0}" == "1" ]]; then
    echo ""
    echo "[archive] Copying $orbit upstream products to sector${sector}/upstream/ ..."
    for camccd in "${available_camccds[@]}"; do
        cam=${camccd%%:*}
        ccd=${camccd##*:}
        src="$dtarget_base/cam${cam}-ccd${ccd}"
        dst="sector${sector}/upstream/cam${cam}-ccd${ccd}"
        mkdir -p "$dst/$orbit"
        for f in manifest.tsv ref.fits ref_psf.fits ref_epsf.fits ref_stars.txt ref_frames.txt; do
            if [[ -f "$src/$f" ]]; then cp -p "$src/$f" "$dst/"; fi
        done
        for f in rms_list_tica rms_excluded.txt phot.data .purged; do
            if [[ -f "$src/$orbit/$f" ]]; then cp -p "$src/$orbit/$f" "$dst/$orbit/"; fi
        done
        if [[ -d "$src/$orbit/slice_all" ]]; then cp -rp "$src/$orbit/slice_all" "$dst/$orbit/"; fi
        echo "  cam${cam}_ccd${ccd}/$orbit -> $dst"
    done
fi

echo ""
echo "======================================================"
echo " Incremental orbit pipeline finished."
echo " Sector: $sectoruse"
echo " Orbit : $orbit"
echo " Analysis job: $analysis_job"
echo " Multiple CSV: $MULTIPLE_CSV"
echo " Multiple HTML: $MULTIPLE_HTML"
echo "======================================================"
