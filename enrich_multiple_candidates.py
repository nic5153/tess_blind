#!/usr/bin/env python
"""Catalog counterparts of the multiple-point candidates: Gaia DR3 (all sky),
Pan-STARRS DR2 (dec > -30), DES DR2 (VizieR) and DECaPS DR2 (Galactic plane).

A candidate's position comes from a TESS pixel (21 arcsec), so every catalog
is searched within one TESS pixel (--radius-arcsec, default 21) and the
brightest source in that circle is reported (the star that dominates the
pixel's flux), with its distance and, for Gaia, the number of sources in the
circle. A 4-arcsec search (the old default) almost never contained the
right star.

export_multiple_candidates.py calls enrich_rows() for candidates not looked up
yet (CHECK_CATALOGS=0 or --no-catalogs skips it). Lookups that failed are
retried at the next export; a service that fails 3 times in a row is skipped
for the rest of the run.
"""

import argparse
import csv
import os
import time
import warnings

import numpy as np

try:
    from tqdm import tqdm
except ImportError:
    def tqdm(iterable, **kwargs):
        return iterable


CATALOG_FIELDNAMES = [
    "catalog_status",
    "catalog_matches",
    "color_summary",
    "gaia_source_id",
    "gaia_dist_arcsec",
    "gaia_parallax",
    "gaia_g_mag",
    "gaia_bp_mag",
    "gaia_rp_mag",
    "gaia_bp_rp",
    "gaia_n_sources",
    "panstarrs_dist_arcsec",
    "panstarrs_g_mag",
    "panstarrs_r_mag",
    "panstarrs_i_mag",
    "panstarrs_z_mag",
    "panstarrs_y_mag",
    "panstarrs_g_r",
    "panstarrs_r_i",
    "des_dist_arcsec",
    "des_g_mag",
    "des_r_mag",
    "des_i_mag",
    "des_z_mag",
    "des_y_mag",
    "des_g_r",
    "des_r_i",
    "decaps_match_count",
    "decaps_dist_arcsec",
    "decaps_g_mag",
    "decaps_r_mag",
    "decaps_i_mag",
    "decaps_z_mag",
    "decaps_y_mag",
    "decaps_g_r",
    "decaps_r_i",
]

RA_FIELDS = ["ra", "RA", "RA_deg", "ra_deg"]
DEC_FIELDS = ["dec", "DEC", "Dec", "DEC_deg", "dec_deg"]

MAG_COLUMNS = {
    "g": ["gMeanPSFMag", "gMeanKronMag", "gPSFMag", "gmag", "g_mag", "mean_mag_g", "g"],
    "r": ["rMeanPSFMag", "rMeanKronMag", "rPSFMag", "rmag", "r_mag", "mean_mag_r", "r"],
    "i": ["iMeanPSFMag", "iMeanKronMag", "iPSFMag", "imag", "i_mag", "mean_mag_i", "i"],
    "z": ["zMeanPSFMag", "zMeanKronMag", "zPSFMag", "zmag", "z_mag", "mean_mag_z", "z"],
    "y": ["yMeanPSFMag", "yMeanKronMag", "yPSFMag", "Ymag", "ymag", "y_mag", "mean_mag_y", "y"],
}

# VizieR servers to try in turn (the CDS one was down on 2026-12-12).
VIZIER_SERVERS = ["vizier.cds.unistra.fr", "vizier.cfa.harvard.edu"]
SERVICES = ["Gaia", "Pan-STARRS", "DES", "DECaPS"]
MAX_FAILS_IN_ROW = 3


def parse_args(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument(
        "infile",
        nargs="?",
        default="multiple_candidates.csv",
        help="Input CSV from export_multiple_candidates.py. Default: multiple_candidates.csv",
    )
    parser.add_argument(
        "--output",
        default="multiple_candidates_enriched.csv",
        help="Output enriched CSV. Default: multiple_candidates_enriched.csv",
    )
    parser.add_argument(
        "--sleep",
        type=float,
        default=0.4,
        help="Seconds to sleep between candidates. Default: 0.4",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Only process the first N input rows. Useful for testing.",
    )
    parser.add_argument(
        "--radius-arcsec",
        type=float,
        default=21.0,
        help="Gaia/DES search radius in arcsec (one TESS pixel). Default: 21.",
    )
    parser.add_argument(
        "--panstarrs-radius-arcsec",
        type=float,
        default=21.0,
        help="Pan-STARRS search radius in arcsec. Default: 21.",
    )
    parser.add_argument(
        "--decaps-box-arcmin",
        type=float,
        default=3.0,
        help="Half-width of the DECaPS RA/Dec box search in arcmin. Default: 3.",
    )
    parser.add_argument(
        "--decaps-match-radius-arcsec",
        type=float,
        default=21.0,
        help=(
            "Radius in arcsec within which the brightest DECaPS source is reported. "
            "The broader DECaPS box count is still recorded. Default: 21."
        ),
    )
    parser.add_argument("--no-gaia", action="store_true", help="Skip Gaia DR3.")
    parser.add_argument("--no-panstarrs", action="store_true", help="Skip Pan-STARRS DR2.")
    parser.add_argument("--no-des", action="store_true", help="Skip DES DR2.")
    parser.add_argument("--no-decaps", action="store_true", help="Skip DECaPS DR2.")
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-query rows even if the output CSV already has catalog data.",
    )
    parser.add_argument(
        "--checkpoint-every",
        type=int,
        default=25,
        help="Write partial output every N processed rows. Default: 25.",
    )
    return parser.parse_args(argv)


def clean_value(value):
    if value is None or np.ma.is_masked(value):
        return None
    if hasattr(value, "item"):
        value = value.item()
    if isinstance(value, bytes):
        value = value.decode("utf-8", errors="replace")
    if isinstance(value, str):
        text = value.strip()
        if text in ("", "--", "nan", "NaN"):
            return None
        return text
    try:
        if not np.isfinite(value):
            return None
    except TypeError:
        pass
    return value


def as_float(value):
    value = clean_value(value)
    if value is None:
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def fmt(value, digits=4):
    value = clean_value(value)
    if value is None:
        return ""
    number = as_float(value)
    if number is not None:
        return f"{number:.{digits}f}"
    return str(value)


def fmt_identifier(value):
    value = clean_value(value)
    if value is None:
        return ""
    try:
        return str(int(value))
    except (TypeError, ValueError, OverflowError):
        return str(value)


def get_row_float(row, names):
    for name in names:
        value = as_float(row.get(name, ""))
        if value is not None:
            return value
    return None


def row_key(row):
    plot_file = str(row.get("plot_file", "")).replace("\\", "/")
    if plot_file:
        return ("plot_file", plot_file)
    return (
        "coords",
        str(row.get("sector", "")),
        str(row.get("cam_ccd", "")),
        str(row.get("orbit", "")),
        str(row.get("rms_date", "")),
        str(row.get("ra", "")),
        str(row.get("dec", "")),
    )


def read_csv(path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        fieldnames = list(reader.fieldnames or [])
        rows = list(reader)
    return fieldnames, rows


def write_csv(path, fieldnames, rows):
    tmp_path = f"{path}.tmp"
    with open(tmp_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    os.replace(tmp_path, path)


def merge_existing_output(rows, output_path):
    if not os.path.exists(output_path) or os.path.getsize(output_path) == 0:
        return
    _, existing_rows = read_csv(output_path)
    existing_by_key = {row_key(row): row for row in existing_rows}
    for row in rows:
        previous = existing_by_key.get(row_key(row))
        if previous is None:
            continue
        for field in CATALOG_FIELDNAMES:
            if previous.get(field, "") != "":
                row[field] = previous[field]


def needs_lookup(row, args):
    """Not looked up yet, a lookup that failed, or one from before the
    one-TESS-pixel search (no gaia_n_sources)."""
    if args.force:
        return True
    status = str(row.get("catalog_status", ""))
    if status == "" or status.startswith("WARNING"):
        return True
    return not args.no_gaia and status == "ok" and row.get("gaia_n_sources", "") == ""


def ensure_fields(fieldnames):
    out = list(fieldnames)
    for field in CATALOG_FIELDNAMES:
        if field not in out:
            out.append(field)
    return out


def table_column(table_or_row, names):
    colnames = getattr(table_or_row, "colnames", None)
    if colnames is None and hasattr(table_or_row, "table"):
        colnames = table_or_row.table.colnames
    if colnames is None and hasattr(table_or_row, "_table"):
        colnames = table_or_row._table.colnames
    if colnames is None:
        return None

    exact = set(colnames)
    lower = {name.lower(): name for name in colnames}
    for name in names:
        if name in exact:
            return name
        if name.lower() in lower:
            return lower[name.lower()]
    return None


def record_value(record, names):
    col = table_column(record, names)
    if col is None:
        return None
    try:
        return clean_value(record[col])
    except Exception:
        return None


def color_value(a, b):
    a = as_float(a)
    b = as_float(b)
    if a is None or b is None:
        return ""
    return fmt(a - b)


def set_band_values(outrow, prefix, record):
    values = {}
    for band, names in MAG_COLUMNS.items():
        values[band] = record_value(record, names)
        outrow[f"{prefix}_{band}_mag"] = fmt(values[band])
    outrow[f"{prefix}_g_r"] = color_value(values.get("g"), values.get("r"))
    outrow[f"{prefix}_r_i"] = color_value(values.get("r"), values.get("i"))
    return values


def table_distances(table, sc, dist_names, dist_multiplier, ra_names, dec_names):
    """Distance (arcsec) of every row from sc; NaN where unknown."""
    dist_col = table_column(table, dist_names) if dist_names else None
    if dist_col is not None:
        distances = np.array([as_float(value) for value in table[dist_col]], dtype=float)
        return distances * dist_multiplier
    ra_col = table_column(table, ra_names)
    dec_col = table_column(table, dec_names)
    if ra_col is None or dec_col is None:
        return np.full(len(table), np.nan)
    from astropy.coordinates import SkyCoord

    ra = np.array([as_float(v) for v in table[ra_col]], dtype=float)
    dec = np.array([as_float(v) for v in table[dec_col]], dtype=float)
    ok = np.isfinite(ra) & np.isfinite(dec)
    distances = np.full(len(table), np.nan)
    if ok.any():
        distances[ok] = sc.separation(SkyCoord(ra[ok], dec[ok], unit="deg")).arcsec
    return distances


def brightest_within(table, sc, radius_arcsec, mag_names, dist_names, dist_multiplier,
                     ra_names, dec_names):
    """Index, distance (arcsec) and count of sources within radius_arcsec;
    the index is the brightest source by the first of mag_names the table has
    (the nearest one if none has a magnitude). (None, None, 0) if empty."""
    if len(table) == 0:
        return None, None, 0
    distances = table_distances(table, sc, dist_names, dist_multiplier, ra_names, dec_names)
    inside = np.flatnonzero(np.isfinite(distances) & (distances <= radius_arcsec))
    if inside.size == 0:
        return None, None, 0
    mags = None
    for names in mag_names:
        col = table_column(table, names)
        if col is not None:
            mags = np.array([as_float(table[col][i]) for i in inside], dtype=float)
            if np.isfinite(mags).any():
                break
            mags = None
    if mags is None:
        best = int(inside[np.argmin(distances[inside])])
    else:
        mags = np.where(np.isfinite(mags), mags, np.inf)
        best = int(inside[np.argmin(mags)])
    return best, float(distances[best]), int(inside.size)


def add_match(matches, text):
    matches.append(text)


def add_color(colors, label, value):
    if value:
        colors.append(f"{label}={value}")


def query_gaia(outrow, sc, radius_arcsec, matches, colors):
    from astroquery.gaia import Gaia
    import astropy.units as astrou

    Gaia.MAIN_GAIA_TABLE = "gaiadr3.gaia_source"
    Gaia.ROW_LIMIT = 1000
    job = Gaia.cone_search_async(sc, radius=radius_arcsec * astrou.arcsec)
    table = job.get_results()

    best_idx, dist, count = brightest_within(
        table, sc, radius_arcsec, [["phot_g_mean_mag"]],
        ["dist", "DIST"], 3600.0, ["ra", "RA"], ["dec", "DEC"],
    )
    outrow["gaia_n_sources"] = str(count)
    if best_idx is None:
        return
    record = table[best_idx]

    outrow["gaia_source_id"] = fmt_identifier(record_value(record, ["source_id"]))
    outrow["gaia_dist_arcsec"] = fmt(dist)
    outrow["gaia_parallax"] = fmt(record_value(record, ["parallax"]))
    g_mag = record_value(record, ["phot_g_mean_mag"])
    bp_mag = record_value(record, ["phot_bp_mean_mag"])
    rp_mag = record_value(record, ["phot_rp_mean_mag"])
    outrow["gaia_g_mag"] = fmt(g_mag)
    outrow["gaia_bp_mag"] = fmt(bp_mag)
    outrow["gaia_rp_mag"] = fmt(rp_mag)
    outrow["gaia_bp_rp"] = color_value(bp_mag, rp_mag)

    add_match(matches, f"Gaia G={fmt(g_mag, 2)} at {fmt(dist, 1)}\" "
                       f"(brightest of {count} within {radius_arcsec:.0f}\")")
    add_color(colors, "Gaia BP-RP", outrow["gaia_bp_rp"])


def band_text(outrow, prefix):
    for band in ("r", "g", "i"):
        if outrow.get(f"{prefix}_{band}_mag"):
            return f"{band}={fmt(outrow[f'{prefix}_{band}_mag'], 2)} "
    return ""


def query_panstarrs(outrow, sc, radius_arcsec, matches, colors):
    from astroquery.mast import Catalogs
    import astropy.units as astrou

    if sc.dec.deg < -30.5:  # outside the Pan-STARRS 3pi survey
        return
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="Query returned no results")
        table = Catalogs.query_region(
            sc,
            radius=radius_arcsec * astrou.arcsec,
            catalog="PANSTARRS",
            table="stack",
            data_release="dr2",
        )

    best_idx, dist, count = brightest_within(
        table, sc, radius_arcsec, [MAG_COLUMNS["r"], MAG_COLUMNS["g"]],
        ["distance"], 3600.0,
        ["raMean", "raStack", "ra", "RAJ2000"],
        ["decMean", "decStack", "dec", "DEJ2000"],
    )
    if best_idx is None:
        return
    record = table[best_idx]

    outrow["panstarrs_dist_arcsec"] = fmt(dist)
    set_band_values(outrow, "panstarrs", record)

    add_match(matches, f"PS1 {band_text(outrow, 'panstarrs')}at {fmt(dist, 1)}\"")
    add_color(colors, "PS1 g-r", outrow["panstarrs_g_r"])
    add_color(colors, "PS1 r-i", outrow["panstarrs_r_i"])


def query_des(outrow, sc, radius_arcsec, matches, colors):
    from astroquery.vizier import Vizier
    import astropy.units as astrou

    result = None
    errors = []
    for server in VIZIER_SERVERS:
        vizier = Vizier(columns=["**"], row_limit=200)
        vizier.VIZIER_SERVER = server
        vizier.TIMEOUT = 30
        try:
            result = vizier.query_region(
                sc,
                radius=radius_arcsec * astrou.arcsec,
                catalog="II/371/des_dr2",
            )
            break
        except Exception as exc:
            errors.append(f"{server}: {exc}")
    if result is None:
        raise RuntimeError("; ".join(errors))
    table = None
    for candidate in result:
        if len(candidate) > 0:
            table = candidate
            break
    if table is None:
        return

    # Distances from the coordinates: VizieR's _r column is not in arcsec.
    best_idx, dist, count = brightest_within(
        table, sc, radius_arcsec, [MAG_COLUMNS["r"], MAG_COLUMNS["g"]],
        [], 1.0,
        ["RA_ICRS", "RAJ2000", "ra"],
        ["DE_ICRS", "DEJ2000", "dec"],
    )
    if best_idx is None:
        return
    record = table[best_idx]

    outrow["des_dist_arcsec"] = fmt(dist)
    set_band_values(outrow, "des", record)

    add_match(matches, f"DES {band_text(outrow, 'des')}at {fmt(dist, 1)}\"")
    add_color(colors, "DES g-r", outrow["des_g_r"])
    add_color(colors, "DES r-i", outrow["des_r_i"])


def in_decaps_region(row):
    gal_l = get_row_float(row, ["l", "gal_l", "galactic_l"])
    gal_b = get_row_float(row, ["b", "gal_b", "galactic_b"])
    if gal_l is None or gal_b is None:
        return True
    # The original snippet used (l > 124.1) and (l < 6.1), which cannot be
    # satisfied. This treats that as a wrap-around Galactic longitude range.
    return abs(gal_b) < 10.1 and (gal_l > 124.1 or gal_l < 6.1)


def query_decaps(outrow, row, sc, service, box_arcmin, match_radius_arcsec, matches, colors):
    if not in_decaps_region(row):
        return

    ra = sc.ra.deg
    dec = sc.dec.deg
    half_width = box_arcmin / 60.0
    query = (
        "SELECT TOP 50 * FROM decaps_dr2.object "
        f"WHERE ra BETWEEN {ra - half_width} AND {ra + half_width} "
        f"AND dec BETWEEN {dec - half_width} AND {dec + half_width}"
    )
    result = service.search(query)
    table = result.to_table()
    outrow["decaps_match_count"] = str(len(table))
    if len(table) == 0:
        return

    best_idx, dist, count = brightest_within(
        table, sc, match_radius_arcsec, [MAG_COLUMNS["r"], MAG_COLUMNS["g"]],
        [], 1.0, ["ra", "RA"], ["dec", "DEC"],
    )
    if best_idx is None:
        return
    record = table[best_idx]

    outrow["decaps_dist_arcsec"] = fmt(dist)
    set_band_values(outrow, "decaps", record)

    add_match(matches, f"DECaPS {band_text(outrow, 'decaps')}at {fmt(dist, 1)}\"")
    add_color(colors, "DECaPS g-r", outrow["decaps_g_r"])
    add_color(colors, "DECaPS r-i", outrow["decaps_r_i"])


def enrich_row(row, args, decaps_service, skip=()):
    """Look up one candidate. Returns the services that failed; services in
    skip are not queried and count as failed (retried next time)."""
    from astropy.coordinates import SkyCoord

    ra = get_row_float(row, RA_FIELDS)
    dec = get_row_float(row, DEC_FIELDS)
    for field in CATALOG_FIELDNAMES:
        row[field] = ""
    if ra is None or dec is None:
        row["catalog_status"] = "missing ra/dec"
        return []

    sc = SkyCoord(ra, dec, unit="deg")
    matches = []
    colors = []
    errors = []
    failed = []

    queries = []
    if not args.no_gaia:
        queries.append(("Gaia", lambda: query_gaia(row, sc, args.radius_arcsec, matches, colors)))
    if not args.no_panstarrs:
        queries.append(("Pan-STARRS", lambda: query_panstarrs(
            row, sc, args.panstarrs_radius_arcsec, matches, colors)))
    if not args.no_des:
        queries.append(("DES", lambda: query_des(row, sc, args.radius_arcsec, matches, colors)))
    if not args.no_decaps and decaps_service is not None:
        queries.append(("DECaPS", lambda: query_decaps(
            row, row, sc, decaps_service, args.decaps_box_arcmin,
            args.decaps_match_radius_arcsec, matches, colors)))

    for name, query in queries:
        if name in skip:
            errors.append(f"{name}: skipped after {MAX_FAILS_IN_ROW} failures in a row")
            failed.append(name)
            continue
        try:
            query()
        except Exception as exc:
            errors.append(f"{name}: {' '.join(str(exc).split())[:200]}")
            failed.append(name)

    row["catalog_matches"] = "; ".join(matches)
    row["color_summary"] = "; ".join(colors)
    row["catalog_status"] = "ok" if not errors else "WARNING: " + " | ".join(errors)
    return failed


def enrich_rows(rows, args, progress=None):
    """Look up every row that needs it (see needs_lookup). progress(n_done)
    is called after each row, e.g. to write a checkpoint. Returns the number
    of rows looked up."""
    todo = [row for row in rows if needs_lookup(row, args)]
    if args.limit is not None:
        todo = todo[: args.limit]
    if not todo:
        return 0
    try:
        import astroquery  # noqa: F401
    except ImportError:
        print("Catalog lookup skipped: astroquery is not installed")
        return 0

    decaps_service = None
    if not args.no_decaps:
        try:
            import pyvo as vo

            decaps_service = vo.dal.TAPService("https://datalab.noirlab.edu/tap")
        except Exception as exc:
            print(f"WARNING: DECaPS disabled because pyvo/TAP setup failed: {exc}")

    fails_in_row = {name: 0 for name in SERVICES}
    skip = set()
    for n, row in enumerate(tqdm(todo, desc="catalog matches"), start=1):
        failed = enrich_row(row, args, decaps_service, skip)
        for name in SERVICES:
            fails_in_row[name] = fails_in_row[name] + 1 if name in failed else 0
            if fails_in_row[name] >= MAX_FAILS_IN_ROW and name not in skip:
                skip.add(name)
                print(f"Catalog lookup: {name} failed {MAX_FAILS_IN_ROW} times in a row; "
                      "skipped for the rest of this run (retried next time)")
        if args.sleep > 0:
            time.sleep(args.sleep)
        if progress is not None:
            progress(n)

    n_ok = sum(row["catalog_status"] == "ok" for row in todo)
    n_gaia = sum(bool(row.get("gaia_source_id")) for row in todo)
    print(f"Catalog lookup (Gaia/PS1/DES/DECaPS within {args.radius_arcsec:.0f}\"): "
          f"{len(todo)} candidates, {n_gaia} with a Gaia source"
          + (f", {len(todo) - n_ok} with a failed lookup (retried next time)" if n_ok < len(todo) else ""))
    return len(todo)


def main():
    args = parse_args()
    fieldnames, rows = read_csv(args.infile)
    fieldnames = ensure_fields(fieldnames)
    merge_existing_output(rows, args.output)

    def checkpoint(n):
        if args.checkpoint_every > 0 and n % args.checkpoint_every == 0:
            write_csv(args.output, fieldnames, rows)

    processed = enrich_rows(rows, args, progress=checkpoint)
    write_csv(args.output, fieldnames, rows)
    rows_with_matches = sum(1 for row in rows if row.get("catalog_matches", ""))
    rows_with_gaia = sum(1 for row in rows if row.get("gaia_source_id", ""))
    rows_with_panstarrs = sum(1 for row in rows if row.get("panstarrs_dist_arcsec", ""))
    rows_with_des = sum(1 for row in rows if row.get("des_dist_arcsec", ""))
    rows_with_decaps = sum(1 for row in rows if row.get("decaps_dist_arcsec", ""))
    rows_missing_radec = sum(1 for row in rows if row.get("catalog_status", "") == "missing ra/dec")
    print(f"Wrote {len(rows)} rows to {args.output}")
    print(f"Processed {processed} rows; skipped {len(rows) - processed} rows already looked up")
    print(
        "Catalog match summary: "
        f"any={rows_with_matches}, Gaia={rows_with_gaia}, "
        f"Pan-STARRS={rows_with_panstarrs}, DES={rows_with_des}, "
        f"DECaPS={rows_with_decaps}, missing_ra_dec={rows_missing_radec}"
    )


if __name__ == "__main__":
    main()
