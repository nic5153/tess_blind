#!/usr/bin/env bash
# Save one orbit's routed results before the next orbit's analysis overwrites
# them. analysis.sbatch rebuilds sector<N>/{single,multiple,flag} for the orbit
# it is given, and rms_source.py rewrites each cam/ccd's phot.data, so a
# multi-orbit run would otherwise keep only the last orbit.
#
# Run from the directory holding sector<N>/ (WORK_DIR):
#   bash save_orbit_results.sh <sector> <orbit>
# Copies to sector<N>/results/<orbit>/: single/ multiple/ flag/, each cam/ccd's
# phot.data (as phot.data.camC_ccdD), and a backup of the multiple_candidates
# CSVs (with any notes typed into them so far). There is no per-orbit HTML page:
# export_multiple_candidates.py writes one multiple_candidates.html in WORK_DIR
# covering every sector and every orbit saved here.

set -eo pipefail

if [[ $# -ne 2 ]]; then
    echo "Usage: bash $0 <sector> <orbit>"
    exit 1
fi
sector=$1
orbit=$2
sdir="sector${sector}"
out="$sdir/results/$orbit"

rm -rf "$out"
mkdir -p "$out"
for d in single multiple flag; do
    [[ -d "$sdir/$d" ]] && cp -r "$sdir/$d" "$out/"
done
# Only lists made from this orbit's RMS images: a cam/ccd whose source step
# failed, or that is not part of this orbit, still holds another orbit's
# phot.data (purge_orbit_images.sh then keeps its images: results not saved).
for pf in "$sdir"/cam*_ccd*/phot.data; do
    [[ -s "$pf" ]] || continue
    camccd=$(basename "$(dirname "$pf")")
    stale=$(awk '{print $5}' "$pf" | sed -nE 's/.*_day_([0-9]+)_.*/\1/p' | sort -u \
        | grep -vxF -f <(find "$sdir/$camccd/$orbit" -maxdepth 1 -name 'rms_day_*.fits' -printf '%f\n' 2>/dev/null \
                         | sed -E 's/rms_day_([0-9]+)\.fits/\1/') || true)
    if [[ -n "$stale" ]]; then
        [[ -d "$sdir/$camccd/$orbit" ]] && echo "  $camccd: phot.data is not from $orbit's RMS images; not saved"
        continue
    fi
    cp "$pf" "$out/phot.data.$camccd"
done
for f in "${MULTIPLE_CSV:-multiple_candidates.csv}" "${MULTIPLE_ENRICHED_CSV:-multiple_candidates_enriched.csv}"; do
    [[ -f "$f" ]] && cp "$f" "$out/"
done

n=$(find "$out" -name '*.jpg' | wc -l)
echo "Saved $orbit results ($n plots) to $out"
