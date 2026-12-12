#!/usr/bin/env python
"""Known-asteroid check for candidates: which known solar-system objects were
near the candidate position at its peak time, as seen from TESS.

IMCCE SkyBoT (https://ssp.imcce.fr/webservices/skybot/) lists the known
objects in a wide cone around the candidate, with geocentric positions and
distances. SkyBoT cannot compute positions as seen from TESS (it accepts the
TESS observatory code C57 but treats it as the geocentre), and TESS orbits up
to ~375,000 km from Earth: a main-belt asteroid then appears several TESS
pixels away from its geocentric position. So TESS's own position at the peak
time comes from JPL Horizons (spacecraft -95) and each object's position is
shifted to the view from TESS before the distance to the candidate is taken.
Checked on sector 106: (164) Eva, V=11.5, predicted 98" and 122" (geocentric)
from two cam2-ccd4 candidates, lands 1.6" and 2.9" from them seen from TESS.

export_multiple_candidates.py calls check_rows() for rows not checked yet, so
the review page marks candidates with a known asteroid on top of them. Rows
whose lookup failed (no internet, service down) are retried on the next
export. Standalone, to (re)check a CSV and then rebuild the page:

    python asteroid_check.py multiple_candidates.csv [--recheck]
    python export_multiple_candidates.py
"""

import argparse
import csv
import os
import warnings

import numpy as np

ASTEROID_FIELDNAMES = [
    "asteroid_status",
    "asteroid_match",
    "asteroid_dist_arcsec",
    "asteroid_vmag",
    "asteroid_view",
]

# Distance counted as "on top of it" (a TESS pixel is 21 arcsec and the PSF a
# couple of pixels wide), the radius for "nearby", and the SkyBoT cone: wide
# enough that objects down to ~0.4 au from Earth, shifted by the parallax of
# TESS's orbit, are still found.
MATCH_RADIUS_ARCSEC = float(os.environ.get("ASTEROID_MATCH_ARCSEC", 60))
SEARCH_RADIUS_ARCSEC = float(os.environ.get("ASTEROID_SEARCH_ARCSEC", 120))
CONE_ARCMIN = float(os.environ.get("ASTEROID_CONE_ARCMIN", 20))
VIEW = "TESS"  # rows checked before positions were shifted to TESS are redone

_tess_positions = {}


def needs_check(row, recheck=False):
    status = str(row.get("asteroid_status", ""))
    return (recheck or status == "" or status.startswith("error")
            or row.get("asteroid_view", "") != VIEW)


def _values(column, unit):
    import astropy.units as u
    return np.atleast_1d(np.asarray(u.Quantity(column, unit).value, dtype=float))


def tess_position_au(epoch):
    """TESS's geocentric position (au, ICRF equatorial) from JPL Horizons."""
    from astroquery.jplhorizons import Horizons

    key = round(float(epoch.tdb.jd), 6)
    if key not in _tess_positions:
        vec = Horizons(id="-95", location="500@399", epochs=key).vectors(refplane="earth")
        _tess_positions[key] = np.array([float(vec[c][0]) for c in ("x", "y", "z")])
    return _tess_positions[key]


def seen_from(observer_au, ra_deg, dec_deg, geodist_au):
    """Shift geocentric positions (deg, au) to an observer offset from Earth's centre."""
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    vec = geodist_au[:, None] * np.stack(
        [np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)], axis=1)
    vec = vec - observer_au
    ra_obs = np.degrees(np.arctan2(vec[:, 1], vec[:, 0])) % 360.0
    dec_obs = np.degrees(np.arcsin(vec[:, 2] / np.linalg.norm(vec, axis=1)))
    return ra_obs, dec_obs


def query_skybot(ra, dec, peak_time):
    """Return (status, match, dist_arcsec, vmag) for one position and UTC time."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from astroquery.imcce import Skybot

    coord = SkyCoord(float(ra), float(dec), unit="deg")
    epoch = Time(peak_time, scale="utc")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")  # "No objects were found" is a warning
        try:
            table = Skybot.cone_search(coord, CONE_ARCMIN * u.arcmin, epoch, cache=False)
        except RuntimeError as exc:
            if "No solar system object" not in str(exc):
                raise
            table = None
    if table is None or len(table) == 0:
        return "none", "", "", ""

    ra_t, dec_t = seen_from(tess_position_au(epoch), _values(table["RA"], u.deg),
                            _values(table["DEC"], u.deg), _values(table["geodist"], u.au))
    dist = coord.separation(SkyCoord(ra_t, dec_t, unit="deg")).arcsec
    near = np.flatnonzero(dist <= SEARCH_RADIUS_ARCSEC)
    if near.size == 0:
        return "none", "", "", ""
    i = int(near[np.argmin(dist[near])])

    name = str(table["Name"][i])
    if "Number" in table.colnames and str(table["Number"][i]) not in ("", "--", "0", "-1"):
        name = f"({table['Number'][i]}) {name}"
    if "Type" in table.colnames:
        name = f"{name} [{table['Type'][i]}]"
    if "RA_rate" in table.colnames and "DEC_rate" in table.colnames:
        rate = np.hypot(_values(table["RA_rate"], u.arcsec / u.h)[i],
                        _values(table["DEC_rate"], u.arcsec / u.h)[i])
        name = f"{name}, moving {rate:.0f}\"/h"
    if near.size > 1:
        name = f"{name} (+{near.size - 1} more within {SEARCH_RADIUS_ARCSEC:.0f}\")"
    vmag = f"{_values(table['V'], u.mag)[i]:.1f}" if "V" in table.colnames else ""
    status = "match" if dist[i] <= MATCH_RADIUS_ARCSEC else "nearby"
    return status, name, f"{dist[i]:.1f}", vmag


def check_rows(rows, recheck=False):
    """Fill the asteroid fields of rows that have not been checked yet.

    Status: match (closest known object within MATCH_RADIUS_ARCSEC), nearby
    (only farther ones within SEARCH_RADIUS_ARCSEC), none, no peak time, or
    error: ... (retried next time).
    """
    todo = [r for r in rows if needs_check(r, recheck)]
    if not todo:
        return 0
    try:
        from astroquery.imcce import Skybot
        from astroquery.jplhorizons import Horizons
    except ImportError:
        print("Asteroid check skipped: astroquery is not installed")
        return 0
    Skybot.TIMEOUT = 30  # seconds per request
    Horizons.TIMEOUT = 30

    n_match = 0
    n_fail_in_row = 0
    for k, row in enumerate(todo):
        if n_fail_in_row >= 3:
            print(f"Asteroid check: lookups failed 3 times in a row; {len(todo) - k} candidates "
                  "left for the next export")
            todo = todo[:k]
            break
        peak = str(row.get("peak_time", "")).strip()
        if not peak or row.get("ra", "") in ("", None) or row.get("dec", "") in ("", None):
            row.update(asteroid_status="no peak time", asteroid_match="",
                       asteroid_dist_arcsec="", asteroid_vmag="", asteroid_view=VIEW)
            continue
        view = VIEW
        try:
            status, match, dist, vmag = query_skybot(row["ra"], row["dec"], peak)
        except Exception as exc:  # network, service or parsing problem
            msg = " ".join(f"{type(exc).__name__}: {exc}".split())
            status, match, dist, vmag, view = f"error: {msg}"[:200], "", "", "", ""
        row.update(asteroid_status=status, asteroid_match=match,
                   asteroid_dist_arcsec=dist, asteroid_vmag=vmag, asteroid_view=view)
        n_match += status == "match"
        n_fail_in_row = n_fail_in_row + 1 if status.startswith("error") else 0
    n_err = sum(str(r["asteroid_status"]).startswith("error") for r in todo)
    print(f"Asteroid check (SkyBoT, shifted to the view from TESS): {len(todo)} candidates "
          f"checked, {n_match} with a known asteroid within {MATCH_RADIUS_ARCSEC:.0f}\""
          + (f", {n_err} failed (retried next time)" if n_err else ""))
    return len(todo)


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("csv", nargs="?", default="multiple_candidates.csv")
    parser.add_argument("--recheck", action="store_true", help="Query every row again.")
    args = parser.parse_args()

    with open(args.csv, newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    for name in ["peak_time"] + ASTEROID_FIELDNAMES:
        if name not in fieldnames:
            fieldnames.append(name)
    check_rows(rows, recheck=args.recheck)
    with open(args.csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Updated {args.csv}; rebuild the page with export_multiple_candidates.py")


if __name__ == "__main__":
    main()
