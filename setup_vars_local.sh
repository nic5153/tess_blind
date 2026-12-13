#!/usr/bin/env bash
# Local replacement for ~/setup_vars.sh on HPCC, for any Linux machine (Pop!_OS,
# Ubuntu, WSL on Windows). Source it before running anything:
#
#   source setup_vars_local.sh
#
#   TESS_LOCAL_ROOT  one folder holding everything (like tess_blind_data on HPCC):
#                    set it before sourcing to use an external drive, e.g.
#                    export TESS_LOCAL_ROOT=/media/$USER/MyDrive/tess_blind_data
#                    Default: /mnt/d/tess_blind_data on WSL (the D: drive),
#                    otherwise ~/tess_blind_data.
#   DATA_DIR      = $TESS_LOCAL_ROOT/tica        upstream products
#   WORK_DIR      = $TESS_LOCAL_ROOT/photometry  sector*/ outputs; run
#                                                orbit_pipeline.sbatch from here
#   RAW_CACHE     = $TESS_LOCAL_ROOT/raw_cache   downloads (deleted per slice)
#   TESS_CODE_DIR = this repository (scripts are called from here, not copied)
#
# It also puts local_slurm/ (sbatch/squeue stand-ins) first on PATH, selects the
# Python photometry (PHOT_BACKEND=python) in place of ISIS phot2, and activates
# the conda env TESS_CONDA_ENV (default "tess").

export TESS_CODE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SETUP_VARS="$TESS_CODE_DIR/setup_vars_local.sh"
if [[ -z "${TESS_LOCAL_ROOT:-}" ]]; then
    if grep -qi microsoft /proc/version 2>/dev/null && [[ -d /mnt/d ]]; then
        TESS_LOCAL_ROOT=/mnt/d/tess_blind_data      # WSL: the Windows D: drive
    else
        TESS_LOCAL_ROOT=$HOME/tess_blind_data
    fi
fi
export TESS_LOCAL_ROOT
# A data folder set by you (e.g. on an external drive) must already exist: if
# the drive is not mounted, stop instead of quietly filling the internal disk.
if [[ "$TESS_LOCAL_ROOT" != "$HOME/tess_blind_data" && ! -d "$TESS_LOCAL_ROOT" ]]; then
    echo "ERROR: TESS_LOCAL_ROOT=$TESS_LOCAL_ROOT does not exist (is the drive mounted?)." >&2
    echo "       Mount the drive, or create the folder first: mkdir -p \"$TESS_LOCAL_ROOT\"" >&2
    return 1 2>/dev/null || exit 1
fi

# All paths come from TESS_LOCAL_ROOT (values left over in the shell from
# another setup file are overwritten). Separate trees per compression setting,
# so lossless and lossy runs can be compared (tica/ + photometry/ vs tica_q4/ + ...).
suffix=${COMPRESS_Q:+_q${COMPRESS_Q}}
export DATA_DIR="$TESS_LOCAL_ROOT/tica$suffix"
export WORK_DIR="$TESS_LOCAL_ROOT/photometry$suffix"
unset suffix
export LOG_DIR="$WORK_DIR/logs"
export RAW_CACHE="$TESS_LOCAL_ROOT/raw_cache"
export TICA_URL=${TICA_URL:-https://archive.stsci.edu/hlsps/tica}

# Downstream: Python photometry instead of ISIS, local SLURM stand-ins, and an
# optional tesstools/ folder (analysis.sbatch skips matchbkgtolc.py without it).
export PHOT_BACKEND=python
export LOCAL_SLURM=1
# Delete each orbit's difference-image tarballs once orbit_pipeline has
# finished it. Set PURGE_IMAGES=0 to keep them (e.g. to rerun photometry or
# compare compression settings on the images themselves).
export PURGE_IMAGES=${PURGE_IMAGES:-1}
export TESSTOOLS_DIR=${TESSTOOLS_DIR:-$TESS_CODE_DIR/tesstools}
case ":$PATH:" in
    *":$TESS_CODE_DIR/local_slurm:"*) ;;
    *) export PATH="$TESS_CODE_DIR/local_slurm:$PATH" ;;
esac

# Parallel workers (upstream slices and local array tasks). Each needs ~0.5 GB
# of RAM; raise NPROC on a machine with more cores and memory.
export NPROC=${NPROC:-4}
# The light-curve merge runs as a single task (collect_phot.py).
export COPY_PHOT_ARRAY=${COPY_PHOT_ARRAY:-0-0}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
# Print Python progress immediately (output piped into logs is otherwise buffered).
export PYTHONUNBUFFERED=1

# ---- upstream processing knobs (defaults shown) -------------------------------
# SLICE_SIZE=auto        frames per slice; auto = round(N_halforbit/450) like HPCC
# HALF_SPLIT=midpoint    split orbits without a mid-orbit gap at the midpoint
# REF_NFRAMES=20         lowest-background frames median-combined into ref.fits
# REF_NCAND=60           candidates screened for the reference
# SUB_MODE=reference     reference | adjacent (frame minus its neighbor in time)
# KERNEL_METHOD=lstsq    lstsq (real-space, ISIS-like) | photutils (Fourier matching)
# KERNEL_HALF=2          lstsq kernel half-width: 2 -> 5x5 kernel
# NTILE=4                NTILE x NTILE kernel/PSF tiles across the CCD
# KSIZE=13               PSF / kernel stamp size [pix]
# DIFF_BKG_BOX=16        Background2D box for sky removal on the difference image
# COLUMN_CLEAN=1         remove column offsets, zero noisy (bleed/smear) columns
# COLMASK_NSIG=5         a column is zeroed if its noise > this x the typical column
# COLMASK_GROW=1         also zero this many neighboring columns on each side
# SKY_BOX=64             block size of the frame sky map stored in bkg_<name>
# INTERP_MODE=header     header | full: interp_ carries only the WCS header, or the
#                        full registered frame (doubles disk use)
# COMPRESS_Q=            fpack RICE quantize level for lossy test (empty = off)
# IMAGE_COMPRESS=off     difference images in images.tar: off | lossless (bit-identical,
#                        ~15% smaller) | q<N> (RICE at noise/N; q16 ~80% smaller, adds
#                        1.8% of the noise in quadrature). Also --compress on run scripts.
# RMS_QUAL_MASK=-1       QUAL_BIT bits that exclude a frame from rms_list_tica
# KEEP_RAW=0             1 keeps downloaded FFIs (compressed .fz when COMPRESS_Q set)
# EPSF_OVERSAMP=2        ePSF oversampling for the PSF photometry
# ---- photometry knobs (phot_slice.py) -----------------------------------------
# PHOT_FIT_SHAPE=5       PSF fit box [pix]
# PHOT_XY_OFFSET=0.5     added to phot.data positions (do_photutils_extract.py
#                        stores centroid - 0.5)

# Python environment: conda env TESS_CONDA_ENV (default "tess"); conda is found
# on PATH or in the usual install folders.
export TESS_CONDA_ENV=${TESS_CONDA_ENV:-tess}
if [[ "${CONDA_DEFAULT_ENV:-}" != "$TESS_CONDA_ENV" ]]; then
    if ! command -v conda > /dev/null 2>&1; then
        for base in "$HOME/miniconda3" "$HOME/miniforge3" "$HOME/mambaforge" "$HOME/anaconda3" /opt/conda; do
            if [[ -f "$base/etc/profile.d/conda.sh" ]]; then
                source "$base/etc/profile.d/conda.sh"
                break
            fi
        done
    fi
    if command -v conda > /dev/null 2>&1; then
        eval "$(conda shell.bash hook)"
        conda activate "$TESS_CONDA_ENV" \
            || echo "WARNING: conda env $TESS_CONDA_ENV not found (see flow_readme.txt to create it)" >&2
    else
        echo "WARNING: conda not found; using $(command -v python || command -v python3)" >&2
    fi
fi

mkdir -p "$DATA_DIR" "$WORK_DIR" "$LOG_DIR" "$RAW_CACHE"
