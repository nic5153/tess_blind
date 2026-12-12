#!/usr/bin/env python
"""Known-asteroid check for candidates: which known solar-system objects were
near the candidate position at its peak time, as seen from TESS.

Uses IMCCE SkyBoT (https://ssp.imcce.fr/webservices/skybot/) through
astroquery, with TESS itself as the observer (code C57): TESS orbits up to
~375,000 km from Earth, which shifts a main-belt asteroid by several TESS
pixels compared with a geocentric prediction.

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

ASTEROID_FIELDNAMES = [
    "asteroid_status",
    "asteroid_match",
    "asteroid_dist_arcsec",
    "asteroid_vmag",
]

# Search radius around the candidate, and the distance counted as "on top of
# it": a TESS pixel is 21 arcsec and the PSF a couple of pixels wide.
SEARCH_RADIUS_ARCSEC = float(os.environ.get("ASTEROID_SEARCH_ARCSEC", 120))
MATCH_RADIUS_ARCSEC = float(os.environ.get("ASTEROID_MATCH_ARCSEC", 60))
TESS_OBSERVER = "C57"


def needs_check(row, recheck=False):
    status = str(row.get("asteroid_status", ""))
    return recheck or status == "" or status.startswith("error")


def _column(table, name):
    return table[name] if name in table.colnames else None


def query_skybot(ra, dec, peak_time):
    """Return (status, match, dist_arcsec, vmag) for one position and UTC time."""
    import astropy.units as u
    from astropy.coordinates import SkyCoord
    from astropy.time import Time
    from astroquery.imcce import Skybot

    coord = SkyCoord(float(ra), float(dec), unit="deg")
    epoch = Time(peak_time, scale="utc")
    try:
        table = Skybot.cone_search(coord, SEARCH_RADIUS_ARCSEC * u.arcsec, epoch,
                                   location=TESS_OBSERVER, cache=False)
    except RuntimeError as exc:
        if "No solar system object" in str(exc):
            return "none", "", "", ""
        raise
    if table is None or len(table) == 0:
        return "none", "", "", ""

    dist = _column(table, "centerdist")
    if dist is None:
        # Older clients: compute the separation from the returned positions.
        objs = SkyCoord(table["RA"], table["DEC"], unit="deg")
        dist = coord.separation(objs).to(u.arcsec)
    dist = u.Quantity(dist, u.arcsec).value
    i = int(dist.argmin())
    number = _column(table, "Number")
    name = str(table["Name"][i])
    if number is not None and str(number[i]) not in ("", "--", "0", "-1"):
        name = f"({number[i]}) {name}"
    kind = _column(table, "Type")
    if kind is not None:
        name = f"{name} [{kind[i]}]"
    vmag = _column(table, "V")
    # QTable columns carry units (V in mag): take the plain number.
    vmag = "" if vmag is None else f"{float(getattr(vmag[i], 'value', vmag[i])):.1f}"
    status = "match" if dist[i] <= MATCH_RADIUS_ARCSEC else "nearby"
    if len(table) > 1:
        name = f"{name} (+{len(table) - 1} more within {SEARCH_RADIUS_ARCSEC:.0f}\")"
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
        import astroquery.imcce  # noqa: F401
    except ImportError:
        print("Asteroid check skipped: astroquery is not installed")
        return 0

    from astroquery.imcce import Skybot
    Skybot.TIMEOUT = 30  # seconds per request

    n_match = 0
    n_fail_in_row = 0
    for k, row in enumerate(todo):
        if n_fail_in_row >= 3:
            print(f"Asteroid check: SkyBoT failed 3 times in a row; {len(todo) - k} candidates "
                  "left for the next export")
            todo = todo[:k]
            break
        peak = str(row.get("peak_time", "")).strip()
        if not peak or row.get("ra", "") in ("", None) or row.get("dec", "") in ("", None):
            row.update(asteroid_status="no peak time", asteroid_match="",
                       asteroid_dist_arcsec="", asteroid_vmag="")
            continue
        try:
            status, match, dist, vmag = query_skybot(row["ra"], row["dec"], peak)
        except Exception as exc:  # network, service or parsing problem
            msg = " ".join(f"{type(exc).__name__}: {exc}".split())
            status, match, dist, vmag = f"error: {msg}"[:200], "", "", ""
        row.update(asteroid_status=status, asteroid_match=match,
                   asteroid_dist_arcsec=dist, asteroid_vmag=vmag)
        n_match += status == "match"
        n_fail_in_row = n_fail_in_row + 1 if status.startswith("error") else 0
    n_err = sum(str(r["asteroid_status"]).startswith("error") for r in todo)
    print(f"Asteroid check (SkyBoT, as seen from TESS): {len(todo)} candidates checked, "
          f"{n_match} with a known asteroid within {MATCH_RADIUS_ARCSEC:.0f}\""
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
