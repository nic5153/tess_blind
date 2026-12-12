"""Write $DATA_DIR/s00XX/camC-ccdD/oXX/rms_list_tica: the frames make_rms.py may
bin into daily RMS images, one name per line in time order.

A frame is left out if
  * its QUAL_BIT has any RMS_QUAL_MASK bit set (default -1: any TICA flag), or
  * its difference image is an outlier (bad frames TICA does not flag; one such
    frame in a day's RMS image yields hundreds of false single-day candidates
    per CCD, all peaking in that frame):
      - residual scatter conv_std > RMS_MAX_NOISE_RATIO (default 3) x the orbit
        median, or
      - kernel flux scale |kscale - 1| > RMS_MAX_KSCALE_DEV (default 0.1), or
      - sky background bkg_med > RMS_MAX_BKG_RATIO (default 2) x the orbit
        median: scattered light near perigee. In sector 106 o1b the kept frames
        on the ramp (background 2-7x normal, noise still under 3x) gave ~1000
        false candidates per CCD on the last day, or
      - a sudden jump: kscale, shift_x, shift_y or conv_std (upward) differs
        from the running median of the RMS_JUMP_WINDOW (default 21) frames
        around it by more than RMS_JUMP_NSIGMA (default 10) x the orbit's
        robust scatter about that running median, and by at least
        RMS_JUMP_MIN_KSCALE (0.002), RMS_JUMP_MIN_SHIFT (0.01 px) or
        RMS_JUMP_MIN_NOISE (0.05 = 5%). Catches momentum dumps: sector 106
        TJD 4240.769, kscale 1.004 -> 0.983 and a 0.07 px pointing jump for
        three frames, conv_std up only 5-27%. Slow trends follow the running
        median and are not flagged.

Excluded frames and reasons go to oXX/rms_excluded.txt. Frames stay in the
slice tarballs and light curves; only the RMS images skip them.

--dry-run writes nothing and reports how many frames the rules leave out,
compared with the old rules (noise, kscale, flags only), by day and reason.
It also works on purged orbits (reads slice_all/).
"""
import argparse
import glob
import os
from collections import Counter

import numpy as np

import tica_common as tc

parser = argparse.ArgumentParser()
parser.add_argument("--sector", type=int, required=True)
parser.add_argument("--cam", type=int, required=True)
parser.add_argument("--ccd", type=int, required=True)
parser.add_argument("--orbit", required=True)
parser.add_argument("--dry-run", action="store_true",
                    help="report what would be left out; write nothing")
args = parser.parse_args()

mask = tc.env_int("RMS_QUAL_MASK", -1)
max_noise = tc.env_float("RMS_MAX_NOISE_RATIO", 3.0)
max_kdev = tc.env_float("RMS_MAX_KSCALE_DEV", 0.1)
max_bkg = tc.env_float("RMS_MAX_BKG_RATIO", 2.0)
jump_window = tc.env_int("RMS_JUMP_WINDOW", 21)
jump_nsig = tc.env_float("RMS_JUMP_NSIGMA", 10.0)
jump_min = {
    "kscale": tc.env_float("RMS_JUMP_MIN_KSCALE", 0.002),
    "shift_x": tc.env_float("RMS_JUMP_MIN_SHIFT", 0.01),
    "shift_y": tc.env_float("RMS_JUMP_MIN_SHIFT", 0.01),
    "conv_std": tc.env_float("RMS_JUMP_MIN_NOISE", 0.05),  # fraction of running median
}
COLS = ("conv_std", "kscale", "bkg_med", "shift_x", "shift_y")
OLD_RULES = {"missing", "qual", "noise", "kscale"}

orbit_dir = os.path.join(tc.ccd_dir(args.sector, args.cam, args.ccd), args.orbit)
label = f"cam{args.cam}-ccd{args.ccd} {args.orbit}"

# Purged orbits keep the merged slice metadata in slice_all/ (orbit_pipeline).
purged = os.path.exists(os.path.join(orbit_dir, ".purged"))
if purged:
    if not args.dry_run:
        raise SystemExit(f"{label}: difference images purged; only --dry-run is possible")
    slice_dirs = [os.path.join(orbit_dir, "slice_all")]
    missing = []
    expected = set()
else:
    expected = {r["slice"] for r in tc.read_manifest(args.sector, args.cam, args.ccd)
                if r["orbit"] == args.orbit}
    done = {os.path.basename(os.path.dirname(p))
            for p in glob.glob(f"{orbit_dir}/slice[0-9]*/.done")}
    missing = sorted(expected - done)
    slice_dirs = [os.path.join(orbit_dir, s) for s in sorted(done)]

frames = {}  # name -> {"tjd", "qual", COLS...}
for sdir in slice_dirs:
    with open(os.path.join(sdir, ".quality")) as f:
        for line in f:
            name, qual, tjd = line.split()
            frames[name] = {"tjd": float(tjd), "qual": int(qual), **{c: np.nan for c in COLS}}
    stats = os.path.join(sdir, ".stats.tsv")
    if os.path.exists(stats):
        with open(stats) as f:
            header = f.readline().rstrip("\n").split("\t")
            for line in f:
                row = dict(zip(header, line.rstrip("\n").split("\t")))
                fr = frames.get(row.get("name"))
                if fr is None:
                    continue
                for c in COLS:
                    try:
                        fr[c] = float(row.get(c, "nan"))
                    except ValueError:
                        pass

names = sorted(frames, key=lambda n: frames[n]["tjd"])
val = {c: np.array([frames[n][c] for n in names], dtype=float) for c in COLS}


def nanmedian(x):
    return float(np.nanmedian(x)) if np.isfinite(x).any() else np.nan


def running_median(x, window):
    half = window // 2
    out = np.full(len(x), np.nan)
    for i in range(len(x)):
        seg = x[max(0, i - half):i + half + 1]
        seg = seg[np.isfinite(seg)]
        if seg.size:
            out[i] = np.median(seg)
    return out


median_noise = nanmedian(val["conv_std"])
median_bkg = nanmedian(val["bkg_med"])

# Sudden jumps relative to the neighbouring frames.
jumps = {n: [] for n in names}
for c in ("kscale", "shift_x", "shift_y", "conv_std"):
    x = val[c]
    run = running_median(x, jump_window)
    resid = x - run
    sigma = 1.4826 * nanmedian(np.abs(resid))
    floor = jump_min[c] * np.abs(run) if c == "conv_std" else np.full(len(x), jump_min[c])
    thresh = np.fmax(jump_nsig * sigma if np.isfinite(sigma) else 0.0, floor)
    big = (resid > thresh) if c == "conv_std" else (np.abs(resid) > thresh)
    for i in np.flatnonzero(big & np.isfinite(resid)):
        jumps[names[i]].append(f"jump {c}={x[i]:.4g} (neighbours {run[i]:.4g})")

kept, excluded = [], []
rules_hit = {}  # name -> set of rule keys
for name in names:
    fr = frames[name]
    tjd, qual = fr["tjd"], fr["qual"]
    reasons, keys = [], set()
    if qual & (1 << 30):  # set by tica_process_slice.py, not by TICA
        reasons.append("mostly missing pixels")
        keys.add("missing")
    if (qual & ~(1 << 30)) & mask:
        reasons.append(f"QUAL_BIT={qual & ~(1 << 30)}")
        keys.add("qual")
    if np.isfinite(fr["conv_std"]) and fr["conv_std"] > max_noise * median_noise:
        reasons.append(f"conv_std={fr['conv_std']:.0f}>{max_noise:g}x{median_noise:.0f}")
        keys.add("noise")
    if np.isfinite(fr["kscale"]) and abs(fr["kscale"] - 1.0) > max_kdev:
        reasons.append(f"kscale={fr['kscale']:.3f}")
        keys.add("kscale")
    if np.isfinite(fr["bkg_med"]) and fr["bkg_med"] > max_bkg * median_bkg:
        reasons.append(f"bkg={fr['bkg_med']:.0f}>{max_bkg:g}x{median_bkg:.0f}")
        keys.add("bkg")
    if jumps[name]:
        reasons.extend(jumps[name])
        keys.add("jump")
    rules_hit[name] = keys
    (excluded if reasons else kept).append((tjd, name, "; ".join(reasons)))

if args.dry_run:
    old = [n for n in names if rules_hit[n] & OLD_RULES]
    added = [n for n in names if rules_hit[n] and not rules_hit[n] & OLD_RULES]
    why = Counter("bkg" if "bkg" in rules_hit[n] else "jump" for n in added)
    by_day = Counter(int(frames[n]["tjd"]) for n in added)
    days = " ".join(f"{d}:{k}" for d, k in sorted(by_day.items())) or "-"
    print(f"{label}: {len(names)} frames; old rules leave out {len(old)}, new rules "
          f"{len(excluded)} (+{len(added)}: bkg {why['bkg']}, jump {why['jump']}); "
          f"added by day {days}")
    jumped = [n for n in added if "jump" in rules_hit[n]]
    for n in jumped[:10]:
        print(f"    TJD {frames[n]['tjd']:.4f} {'; '.join(jumps[n])}")
    if len(jumped) > 10:
        print(f"    ... and {len(jumped) - 10} more jump frames")
    raise SystemExit(0)

out = os.path.join(orbit_dir, "rms_list_tica")
with open(out + ".tmp", "w") as f:
    for _, name, _ in kept:
        f.write(name + "\n")
os.replace(out + ".tmp", out)
with open(os.path.join(orbit_dir, "rms_excluded.txt"), "w") as f:
    for tjd, name, why in excluded:
        f.write(f"{name} {tjd:.6f} {why}\n")

print(f"{out}: {len(kept)} frames listed, {len(excluded)} excluded "
      f"(median conv_std {median_noise:.0f}, median bkg {median_bkg:.0f}; see rms_excluded.txt)")
for tjd, name, why in excluded[:10]:
    print(f"  excluded TJD {tjd:.4f} {name}: {why}")
if missing:
    print(f"WARNING: {len(missing)} of {len(expected)} slices not processed: "
          f"{', '.join(missing[:10])}{' ...' if len(missing) > 10 else ''}")
    raise SystemExit(1)
