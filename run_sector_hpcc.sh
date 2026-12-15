#!/usr/bin/env bash
# Submit a sector on HPCC as a chain of SLURM jobs, one half-orbit at a time:
#   upstream (one job per CCD)  ->  orbit_pipeline  ->  next half-orbit ...
# Run on a login node after:  source setup_vars_hpcc.sh
#
# Usage:
#   bash run_sector_hpcc.sh --sector N [--cam C] [--ccd D] [--orbit O] [--parallel P]
#                           [--compress MODE] [--after JOBID] [--dry-run]
#
#   --sector N    TESS sector (required)
#   --cam C       camera 1-4, or a comma list like 1,3   (default: all cameras)
#   --ccd D       CCD 1-4, or a comma list like 2,3      (default: all CCDs)
#   --orbit O     half-orbit(s) o1a,o1b,o2a,o2b          (default: all four)
#   --parallel P  CCDs processed at the same time         (default: 4)
#   --compress M  difference-image storage: off (default), lossless
#                 (bit-identical, ~15% smaller) or q<N>, e.g. q16 (~80% smaller,
#                 adds 1.8% of the noise in quadrature); sets IMAGE_COMPRESS
#   --after JOBID start only after that job has ended, e.g. the last
#                 orbit_pipeline job of the sector before (queue sectors)
#   --dry-run     print the sbatch commands without submitting
#
# Examples:
#   bash run_sector_hpcc.sh --sector 102                    # whole sector
#   bash run_sector_hpcc.sh --sector 102 --cam 3 --ccd 3    # one CCD
#   bash run_sector_hpcc.sh --sector 102 --cam 3            # all CCDs of camera 3
#   bash run_sector_hpcc.sh --sector 103 --after 12345678   # queue behind job 12345678
#
# Each orbit_pipeline waits for its upstream jobs (afterany: CCDs whose upstream
# failed are skipped or left unpurged), and each half-orbit's upstream waits for
# the previous orbit_pipeline, so with PURGE_IMAGES=1 only one half-orbit of
# difference images exists at a time. Rerunning resumes: finished slices are
# skipped. Each CCD needs ~50 GB per half-orbit at 200-s cadence, on scratch
# (DATA_DIR); results go to /lustre/work (WORK_DIR).

set -eo pipefail

usage() {
    sed -n '2,33p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
}

sector="" cams="1,2,3,4" ccds="1,2,3,4" orbits="o1a,o1b,o2a,o2b" parallel=4 dry_run=0 after=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --sector)     sector=$2; shift 2 ;;
        --sector=*)   sector=${1#*=}; shift ;;
        --cam)        cams=$2; shift 2 ;;
        --cam=*)      cams=${1#*=}; shift ;;
        --ccd)        ccds=$2; shift 2 ;;
        --ccd=*)      ccds=${1#*=}; shift ;;
        --orbit)      orbits=$2; shift 2 ;;
        --orbit=*)    orbits=${1#*=}; shift ;;
        --parallel)   parallel=$2; shift 2 ;;
        --parallel=*) parallel=${1#*=}; shift ;;
        --compress)   [[ $# -ge 2 ]] || { echo "ERROR: --compress needs off, lossless or q<N>"; exit 1; }
                      export IMAGE_COMPRESS=$2; shift 2 ;;
        --compress=*) export IMAGE_COMPRESS=${1#*=}; shift ;;
        --after)      [[ $# -ge 2 ]] || { echo "ERROR: --after needs a job id"; exit 1; }
                      after=$2; shift 2 ;;
        --after=*)    after=${1#*=}; shift ;;
        --dry-run)    dry_run=1; shift ;;
        -h|--help)    usage; exit 0 ;;
        *) echo "ERROR: unknown option '$1'"; echo; usage; exit 1 ;;
    esac
done

if [[ ! "$sector" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --sector is required (a number)"; echo; usage; exit 1
fi
if [[ ! "$parallel" =~ ^[0-9]+$ || "$parallel" -lt 1 ]]; then
    echo "ERROR: --parallel must be a positive number"; exit 1
fi
if [[ -n "$after" && ! "$after" =~ ^[0-9]+$ ]]; then
    echo "ERROR: --after takes a SLURM job id (a number)"; exit 1
fi
if [[ ! "${IMAGE_COMPRESS:-off}" =~ ^(off|none|0|lossless|q[0-9]*\.?[0-9]+)$ ]]; then
    echo "ERROR: --compress takes off, lossless or q<N> such as q16 (got '$IMAGE_COMPRESS')"; exit 1
fi

# cam/ccd pairs -> upstream array tasks (task = 4*(cam-1) + ccd-1, decoded by
# upstream/tica_upstream.sbatch).
tasks=() labels=()
for cam in ${cams//,/ }; do
    for ccd in ${ccds//,/ }; do
        if [[ ! "$cam" =~ ^[1-4]$ || ! "$ccd" =~ ^[1-4]$ ]]; then
            echo "ERROR: --cam and --ccd take values 1-4 (got cam=$cam ccd=$ccd)"; exit 1
        fi
        tasks+=($(( 4 * (cam - 1) + ccd - 1 )))
        labels+=("cam${cam}-ccd${ccd}")
    done
done
array="$(IFS=,; echo "${tasks[*]}")%${parallel}"

for orbit in ${orbits//,/ }; do
    if [[ ! "$orbit" =~ ^o[0-9][ab]$ ]]; then
        echo "ERROR: --orbit values look like o1a, o1b, o2a, o2b (got $orbit)"; exit 1
    fi
done

if [[ -z "${TESS_CODE_DIR:-}" || -z "${TESS_ROOT:-}" || -z "${TESS_SCRATCH:-}" ]]; then
    echo "ERROR: run 'source setup_vars_hpcc.sh' first"
    exit 1
fi
# Refuse to submit if the data or results paths point outside your own folders
# (e.g. a shell where the old ~/setup_vars.sh was sourced afterwards).
for pair in "$DATA_DIR:$TESS_SCRATCH" "$RAW_CACHE:$TESS_SCRATCH" "$WORK_DIR:$TESS_ROOT"; do
    path=${pair%%:*}
    root=${pair#*:}
    if [[ "$path" != "$root"/* ]]; then
        echo "ERROR: $path is outside $root."
        echo "       Run 'source setup_vars_hpcc.sh' again (after any other setup file) and retry."
        exit 1
    fi
done

# sbatch refuses a dependency on a job Slurm no longer remembers; say so plainly.
if [[ -n "$after" && $dry_run -eq 0 ]] && ! scontrol show job "$after" >/dev/null 2>&1; then
    echo "ERROR: Slurm does not know job $after (finished a while ago, or a typo)."
    echo "       If it is done, run again without --after. Nothing was submitted."
    exit 1
fi

submit() {  # print in dry-run mode, otherwise run sbatch and return the job id
    if [[ $dry_run -eq 1 ]]; then
        echo "sbatch $*" >&2
        echo "DRYRUN$RANDOM"
    else
        sbatch "$@"
    fi
}

echo "Sector $sector: ${#tasks[@]} CCD(s) [${labels[*]}], half-orbits ${orbits//,/ }, $parallel at a time"
echo "  DATA_DIR=$DATA_DIR  (temporary: images, downloads)"
echo "  WORK_DIR=$WORK_DIR  (results)  PURGE_IMAGES=$PURGE_IMAGES  IMAGE_COMPRESS=${IMAGE_COMPRESS:-off}"
[[ -n "$after" ]] && echo "  starts after job $after has ended"
[[ $dry_run -eq 1 ]] || mkdir -p "$LOG_DIR" "$WORK_DIR"

prev="$after"
for orbit in ${orbits//,/ }; do
    up=$(submit --parsable --array="$array" ${prev:+--dependency=afterany:$prev} \
        --output="$LOG_DIR/%x.o%A_%a" --error="$LOG_DIR/%x.e%A_%a" \
        "$TESS_CODE_DIR/upstream/tica_upstream.sbatch" "$sector" "$orbit")
    pipe=$(submit --parsable --dependency=afterany:"$up" --chdir="$WORK_DIR" \
        --output="$LOG_DIR/%x.o%j" --error="$LOG_DIR/%x.e%j" \
        "$TESS_CODE_DIR/orbit_pipeline.sbatch" "$sector" "$orbit")
    echo "  $orbit: upstream job $up -> orbit_pipeline job $pipe"
    prev=$pipe
done
[[ $dry_run -eq 1 ]] && echo "(dry run: nothing was submitted)"
echo "Monitor with: squeue -u $USER   (logs in $LOG_DIR)"
