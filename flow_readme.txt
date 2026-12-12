FLOW FOR RMS SOURCE AND PHOTOMETRY

HPCC CODE UPDATE SAFETY:

The HPCC photometry directory also contains run products, logs, plot tarballs,
and recovered review files. Avoid switching branches there unless you know the
working tree is clean and disposable.

Safer update path for HPCC:

bash sync_code_from_codex.sh

This fetches GitHub and restores only code/script files from
origin/hpcc-local-layout (pass another ref to override), leaving sector outputs
and plot exports in place.

HPCC WITH YOUR OWN TICA PROCESSING (branch hpcc-local-layout):

Download and subtract the FFIs yourself (same code as the local version) under
SLURM, instead of relying on someone else's ISIS products. Temporary data goes
to scratch and results to work, laid out like the local tess_blind_data folder:

/lustre/scratch/nimcclur/tess_blind_data/tica        upstream products (temporary)
/lustre/scratch/nimcclur/tess_blind_data/raw_cache   downloads (deleted per slice)
/lustre/work/nimcclur/tess_blind_data/photometry     sector*/ results; logs/ inside

Scratch has no quota (a whole sector, ~850 GB per half-orbit, fits) but HPCC
deletes its oldest files when Lustre is 70% full. Each half-orbit's difference
images are deleted once it is analysed (PURGE_IMAGES=1), and its small upstream
products (reference, frame lists, slice metadata) are copied to
photometry/sector*/upstream/ so nothing needed later lives only on scratch.
/lustre/work has a quota on space AND file count; check it with:
lfs quota -h -u $USER /lustre/work

One-time Python environment on HPCC (in a login shell):
conda create -n tess -c conda-forge python=3.12 astropy photutils astroquery scipy numpy pandas matplotlib tqdm
conda activate tess && pip install tess-point

Check whether compute nodes can reach MAST (prints an HTTP status line if so):
srun -p nocona -t 00:05:00 curl -sI https://archive.stsci.edu/hlsps/tica/ | head -1
If not, prefetch each CCD half-orbit on a login node before its upstream job:
python $TESS_CODE_DIR/upstream/tica_prefetch.py --sector 102 --cam 3 --ccd 3 --orbit o1a

Every session:
cd /home/$USER/work/TESS/photometry      (where the code lives)
source setup_vars_hpcc.sh                (paths above + conda env "tess")

Whole sector, chained jobs per half-orbit (upstream array -> orbit_pipeline):
bash run_sector_hpcc.sh --sector 102                     (whole sector)
bash run_sector_hpcc.sh --sector 102 --cam 3 --ccd 3      (one CCD)
   options: --cam/--ccd take 1-4 or lists like 1,3; --orbit o1a,o2b;
   --parallel N (CCDs at once, default 4); --dry-run (show, don't submit)

Or step by step:
sbatch --array=0-15%4 upstream/tica_upstream.sbatch <sector> <orbit>
cd $WORK_DIR && sbatch $TESS_CODE_DIR/orbit_pipeline.sbatch <sector> <orbit>

Re-plot already processed orbits (light curves exist) and save each orbit:
sbatch -p nocona -c 8 -t 1-00:00:00 --wrap "bash $TESS_CODE_DIR/reanalyze_orbit.sh <sector> o1a o1b o2a o2b"

Redo an orbit from its daily RMS images onward after the frame rules in
upstream/tica_finalize_orbit.py change (needs the orbit's difference images, so
before it is purged; old products are moved to sector<N>/replaced/<orbit>_<date>/):
bash $TESS_CODE_DIR/redo_orbit.sh <sector> <orbit> --dry-run
bash $TESS_CODE_DIR/redo_orbit.sh <sector> <orbit>     # submits orbit_pipeline
If the orbit was already purged, --redownload also moves its purged folders
(frame lists, slice metadata) to replaced/<orbit>_<date>/upstream/ and reruns
upstream (download + subtraction against the existing reference) first;
--after <jobid> makes the jobs wait for a job that is still running:
bash $TESS_CODE_DIR/redo_orbit.sh <sector> <orbit> --redownload --after <jobid>

To keep using the ISIS products instead, source ~/setup_vars.sh as before
(PHOT_BACKEND then defaults to isis).

LOCAL RUNS (Linux laptop such as Pop!_OS, or WSL on Windows):

One-time Python environment:
conda create -n tess -c conda-forge python=3.12 astropy photutils astroquery scipy numpy pandas matplotlib tqdm
conda activate tess && pip install tess-point

In a terminal, from the repository:

source setup_vars_local.sh      (replaces ~/setup_vars.sh: conda env "tess",
                                 local sbatch/squeue, everything under
                                 TESS_LOCAL_ROOT: ~/tess_blind_data by default,
                                 /mnt/d/tess_blind_data on WSL)
To keep the data on an external drive instead, first:
export TESS_LOCAL_ROOT=/media/$USER/<drive>/tess_blind_data

1) Upstream processing. On HPCC the image-subtraction products under DATA_DIR
   were made by someone else's ISIS processing. upstream/ rebuilds the same
   products from MAST TICA FFIs (download -> subtract -> delete raw):

   bash upstream/tica_upstream.sh <sector> [cam|all] [ccd|all] [orbit|all]
   (cam/ccd/orbit default to all; stops if the D: drive would fill up)

   $DATA_DIR/s00XX/camC-ccdD/ref.fits, ref_epsf.fits
   $DATA_DIR/s00XX/camC-ccdD/oXX/rms_list_tica
   $DATA_DIR/s00XX/camC-ccdD/oXX/sliceNNNN/dates
   $DATA_DIR/s00XX/camC-ccdD/oXX/sliceNNNN/images.tar  (conv_*, interp_*, bkg_*)

2) The usual orbit pipeline, run from WORK_DIR (the local sbatch runs each job
   to completion; photometry uses phot_slice.py instead of ISIS phot2):

   cd $WORK_DIR
   bash $TESS_CODE_DIR/orbit_pipeline.sbatch <sector> [orbit|all]
   (orbit defaults to all half-orbits found under DATA_DIR)

   After an orbit is analysed its images.tar files are deleted (PURGE_IMAGES=1,
   the local default) and the orbit is marked .purged so reruns skip it. That
   step is purge_orbit_images.sh; if it stops partway, finish it by hand:
     cd $WORK_DIR && bash $TESS_CODE_DIR/purge_orbit_images.sh <sector> <orbit> --dry-run
     cd $WORK_DIR && bash $TESS_CODE_DIR/purge_orbit_images.sh <sector> <orbit>

3) Or both steps for a whole sector, one half-orbit at a time (disk holds only
   one half-orbit of difference images at once):

   bash run_sector_local.sh <sector> [cam|all] [ccd|all]

Lossy-compression test: prefix both steps with COMPRESS_Q=4 to work in
parallel trees tica_q4/ and photometry_q4/ built from fpack-compressed FFIs.
Settings are listed in setup_vars_local.sh.

PRE PIPELINE:

First: run make_dir.sbatch to create directories

sbatch make_dir.sbatch <sector>

Second: create daily rms images using make_rms_sbatch.sh

sbatch make_rms_sbatch.sh <sector>

PIPELINE:

1) run source.sbatch for the given <sector>:

sbatch source.sbatch <sector> (for entire sector)

sbatch --array=0-0 source.sbatch <sector> <cam> <ccd> <orbit> (for specific cam/ccd/orbit)

2) run photometry with submit_all.sbatch

3) run image_untar.sbatch to untar and produce the slice count image products

sbatch images_untar.sbatch 101

4) perform analysis and make plots with analysis.sbatch

sbatch analysis.sbatch 101 
