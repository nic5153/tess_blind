#!/usr/bin/env python
"""Keep an Excel review sheet of the multiple-point candidates up to date.

Each run reads multiple_candidates.csv (the review page's CSV, written by
export_multiple_candidates.py) and updates one workbook:

  * candidates not in the sheet yet are added as new rows;
  * the automatic columns (peak time, links, asteroid and catalog lookups,
    IN PIPELINE) of existing rows are refreshed;
  * your columns (FLAG(S), STAR TYPE, GAIA?, COMMENTS, TRACKED, and any column
    you add yourself) are never written, so the last call stays yours;
  * rows are never deleted: a candidate that is no longer in the CSV (e.g. its
    orbit was redone) is marked "no (since <date>)" in IN PIPELINE.

Rows are matched by the KEY column (sector/orbit/plot name), so sorting,
filtering, recolouring or inserting columns in Excel is fine (Excel-only
extras such as icon sets, data bars, shapes or threaded comments are not
kept by openpyxl). The previous version is kept as <name>.backup.xlsx.
Close the workbook in Excel first.

    python update_review_sheet.py tess_blind_review.xlsx
    python update_review_sheet.py tess_blind_review.xlsx --csv multiple_candidates.csv
    python update_review_sheet.py tess_blind_review.xlsx --import-from old_sheet.xlsx

By default the CSV is fetched through the review-page tunnel
(--page-url http://localhost:28465/), and the PLOT links point there too.
Needs openpyxl (python -m pip install --user openpyxl).
"""

import argparse
import csv
import io
import math
import os
import re
import shutil
import sys
import urllib.request
import warnings
from datetime import date

try:
    import openpyxl
    from openpyxl.styles import Alignment, Font, PatternFill
    from openpyxl.utils import get_column_letter
    from openpyxl.worksheet.datavalidation import DataValidation
except ImportError:
    sys.exit("update_review_sheet.py needs openpyxl: python -m pip install --user openpyxl")

SHEET = "Candidates"
README = "README"

# Your columns: created once, never written afterwards (except --import-from
# into empty cells).
MANUAL = ["FLAG(S)", "STAR TYPE", "GAIA?", "COMMENTS", "TRACKED"]
FLAG_CHOICES = ["flare", "asteroid", "cosmic ray", "artifact", "variable star",
                "unknown", "other"]

# Automatic columns, in order; the first seven match the hand-made sheet.
AUTO = ["SECTOR", "CAM", "CCD", "ORBIT", "RMS DATE", "RA", "DEC",
        "PEAK (UTC)", "CAND", "PLOT", "ALADIN", "SKY VIEWER",
        "ASTEROID (auto)", "GAIA (auto)", "OTHER CATALOGS (auto)",
        "IN PIPELINE", "KEY"]
LAYOUT = AUTO[:7] + MANUAL + AUTO[7:]
RENAMED = {"SIMBAD": "ALADIN"}  # old automatic column -> its replacement

WIDTHS = {"SECTOR": 8, "CAM": 6, "CCD": 6, "ORBIT": 7, "RMS DATE": 10, "RA": 11, "DEC": 11,
          "FLAG(S)": 14, "STAR TYPE": 14, "GAIA?": 10, "COMMENTS": 40, "TRACKED": 9,
          "PEAK (UTC)": 20, "CAND": 9, "PLOT": 7, "ALADIN": 8, "SKY VIEWER": 11,
          "ASTEROID (auto)": 44, "GAIA (auto)": 42, "OTHER CATALOGS (auto)": 34,
          "IN PIPELINE": 16, "KEY": 60}

FONT = Font(name="Arial", size=10)
LINK_FONT = Font(name="Arial", size=10, color="0563C1", underline="single")
HEAD_FONT = Font(name="Arial", size=10, bold=True)
MANUAL_FILL = PatternFill("solid", fgColor="FFF2CC")  # yours to fill in
AUTO_FILL = PatternFill("solid", fgColor="E7E6E6")    # rewritten every run


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("workbook", help="Review workbook to create or update (.xlsx).")
    parser.add_argument("--csv", help="Read this multiple_candidates.csv instead of the page URL.")
    parser.add_argument("--page-url", default="http://localhost:28465/",
                        help="Review page base URL (tunnel). Default: http://localhost:28465/")
    parser.add_argument("--aladin-host", default="aladin.cds.unistra.fr",
                        help="Aladin Lite server for the ALADIN links (also aladin.u-strasbg.fr).")
    parser.add_argument("--import-from",
                        help="Old hand-made sheet: rows matched by RA/DEC (2\") get TRACKED=yes, "
                             "and its FLAG(S)/GAIA?/COMMENTS go into empty cells.")
    return parser.parse_args()


def read_candidates(args):
    if args.csv:
        with open(args.csv, newline="", encoding="utf-8-sig") as f:
            return list(csv.DictReader(f))
    url = args.page_url.rstrip("/") + "/multiple_candidates.csv"
    try:
        with urllib.request.urlopen(url, timeout=30) as resp:
            text = resp.read().decode("utf-8-sig")
    except OSError as exc:
        sys.exit(f"Could not read {url} ({exc}).\nIs the tunnel and the http.server on HPCC "
                 "running? Or download the CSV and pass --csv.")
    return list(csv.DictReader(io.StringIO(text)))


def key_of(row):
    plot = os.path.basename(str(row.get("plot_file", "")).replace("\\", "/"))
    return f"{row.get('sector', '')}/{row.get('orbit', '')}/{plot}"


def as_number(value, digits=None):
    try:
        number = float(value)
    except (TypeError, ValueError):
        return value or None
    if digits is None and number.is_integer():
        return int(number)
    return round(number, digits) if digits is not None else number


def asteroid_text(row):
    status = row.get("asteroid_status", "")
    if row.get("asteroid_view", "") != "TESS" and status not in ("no peak time",):
        return "not checked yet" if not status else "not checked yet (old geocentric check)"
    vmag = f", V={row['asteroid_vmag']}" if row.get("asteroid_vmag") else ""
    if status == "match":
        return f"YES: {row['asteroid_match']}, {row['asteroid_dist_arcsec']}\" away{vmag}"
    if status == "nearby":
        return f"none on it (closest {row['asteroid_match']}, {row['asteroid_dist_arcsec']}\"{vmag})"
    if status == "none":
        return "none known"
    if status.startswith("error"):
        return "lookup failed (retried at the next export)"
    return status or "not checked yet"


def gaia_text(row):
    status = row.get("catalog_status", "")
    n = row.get("gaia_n_sources", "")
    if not status or (status == "ok" and n == ""):
        return "not looked up yet"
    if row.get("gaia_source_id"):
        parts = [f"G={as_number(row.get('gaia_g_mag'), 2)}"]
        if row.get("gaia_bp_rp"):
            parts.append(f"BP-RP={as_number(row['gaia_bp_rp'], 2)}")
        if row.get("gaia_parallax"):
            parts.append(f"plx={as_number(row['gaia_parallax'], 2)} mas")
        return (f"{' '.join(parts)}, {as_number(row.get('gaia_dist_arcsec'), 1)}\" away "
                f"(brightest of {n} in the pixel; Gaia DR3 {row['gaia_source_id']})")
    if "Gaia:" in status:
        return "lookup failed (retried at the next export)"
    return "no Gaia source within one TESS pixel (21\")"


def other_catalogs_text(row):
    parts = [m.strip() for m in row.get("catalog_matches", "").split(";")
             if m.strip() and not m.strip().startswith("Gaia")]
    failed = [name for name in ("Pan-STARRS", "DES", "DECaPS")
              if f"{name}:" in row.get("catalog_status", "")]
    if failed:
        parts.append(f"({', '.join(failed)} lookup failed; retried at the next export)")
    return "; ".join(parts)


def auto_values(row, page_url, aladin_host):
    cam, ccd = (re.findall(r"\d+", row.get("cam_ccd", "")) + ["", ""])[:2]
    plot_name = os.path.basename(row.get("plot_file", ""))
    cand = re.search(r"_cand(\d+)", plot_name)
    ra, dec = as_number(row.get("ra"), 6), as_number(row.get("dec"), 6)
    links = {}
    if row.get("plot_file"):
        links["PLOT"] = page_url.rstrip("/") + "/" + row["plot_file"].replace("\\", "/").lstrip("/")
    if isinstance(ra, float) and isinstance(dec, float):
        # 3' field: the candidate's pixel and ~4 TESS pixels around it, to see
        # neighbours that can leak into the aperture. The Catalogs panel adds
        # SIMBAD (or Gaia) objects on top.
        links["ALADIN"] = (f"https://{aladin_host}/AladinLite/?target={ra:.6f}%20{dec:+.6f}"
                           "&fov=0.05&survey=P%2FDSS2%2Fcolor")
        links["SKY VIEWER"] = (f"https://www.legacysurvey.org/viewer?ra={ra:.6f}&dec={dec:.6f}"
                               f"&layer=ls-dr10&zoom=14&mark={ra:.6f},{dec:.6f}")
    values = {
        "SECTOR": as_number(row.get("sector")),
        "CAM": f"cam{cam}" if cam else None,
        "CCD": f"ccd{ccd}" if ccd else None,
        "ORBIT": row.get("orbit") or None,
        "RMS DATE": as_number(row.get("rms_date")),
        "RA": ra,
        "DEC": dec,
        "PEAK (UTC)": (row.get("peak_time") or "")[:19] or None,
        "CAND": int(cand.group(1)) if cand else None,
        "PLOT": "plot" if "PLOT" in links else None,
        "ALADIN": "Aladin" if "ALADIN" in links else None,
        "SKY VIEWER": "viewer" if "SKY VIEWER" in links else None,
        "ASTEROID (auto)": asteroid_text(row),
        "GAIA (auto)": gaia_text(row),
        "OTHER CATALOGS (auto)": other_catalogs_text(row) or None,
        "IN PIPELINE": "yes",
        "KEY": key_of(row),
    }
    return values, links


def header_map(ws):
    return {str(c.value).strip(): c.column for c in ws[1] if c.value not in (None, "")}


def new_workbook():
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.title = SHEET
    for col, name in enumerate(LAYOUT, start=1):
        cell = ws.cell(row=1, column=col, value=name)
        cell.font = HEAD_FONT
        cell.fill = MANUAL_FILL if name in MANUAL else AUTO_FILL
        cell.alignment = Alignment(vertical="center", wrap_text=True)
        ws.column_dimensions[get_column_letter(col)].width = WIDTHS.get(name, 12)
    ws.freeze_panes = "A2"
    ws.row_dimensions[1].height = 28

    rd = wb.create_sheet(README)
    lines = [
        ("How this sheet works", True),
        ("update_review_sheet.py adds new multiple-point candidates and rewrites the grey "
         "columns on every run. It never writes the yellow columns, or any column you add.", False),
        ("Yellow (yours): FLAG(S) (pick from the list or type your own), STAR TYPE, GAIA? "
         "(your own check), COMMENTS, TRACKED (yes = on your shortlist).", False),
        ("Grey (automatic): ASTEROID and GAIA are hints from SkyBoT/JPL Horizons and Gaia DR3 "
         "(brightest star within one 21\" TESS pixel); the call is yours.", False),
        ("IN PIPELINE = no (since <date>): the candidate is no longer on the review page "
         "(e.g. its orbit was redone). The row is kept with your notes.", False),
        ("Example row (yellow columns): FLAG(S) = flare | STAR TYPE = M dwarf | GAIA? = yes | "
         "COMMENTS = fast rise, 1.5 h decay; Gaia G=13.2 BP-RP=2.6 | TRACKED = yes", False),
        ("", False),
        (f"{CHOICES_HEADER} (edit this list, no blank lines; the drop-down follows at the "
         "next update):", True),
    ]
    for r, (text, bold) in enumerate(lines, start=1):
        cell = rd.cell(row=r, column=1, value=text)
        cell.font = Font(name="Arial", size=10, bold=bold)
    first = len(lines) + 1
    for i, choice in enumerate(FLAG_CHOICES):
        rd.cell(row=first + i, column=1, value=choice).font = FONT
    rd.column_dimensions["A"].width = 120
    return wb


CHOICES_HEADER = "FLAG(S) choices"


def flag_choices(wb):
    """The drop-down choices listed under the README header (FLAG_CHOICES if none)."""
    if README not in wb.sheetnames:
        return list(FLAG_CHOICES)
    rd = wb[README]
    choices, start = [], None
    for r in range(1, rd.max_row + 1):
        value = rd.cell(r, 1).value
        if start is None:
            if isinstance(value, str) and value.startswith(CHOICES_HEADER):
                start = r
            continue
        if value in (None, ""):
            break
        choices.append(str(value).replace(",", " ").strip())
    return choices or list(FLAG_CHOICES)


def set_flag_dropdown(ws, flag_col, choices):
    """(Re)build the FLAG(S) drop-down as an inline list. A list that points to
    another sheet is saved by Excel as an extension openpyxl cannot read (it
    would be dropped at every update); an inline list is not."""
    keep = []
    for dv in ws.data_validations.dataValidation:
        if not any(rng.min_col <= flag_col <= rng.max_col for rng in dv.sqref.ranges):
            keep.append(dv)
    ws.data_validations.dataValidation = keep
    text = ",".join(choices)
    while len(text) > 250 and choices:  # Excel's limit for an inline list
        choices = choices[:-1]
        text = ",".join(choices)
        print("FLAG(S) choices too long for a drop-down; dropped the last one")
    dv = DataValidation(type="list", formula1=f'"{text}"', allow_blank=True,
                        showErrorMessage=False)  # typing your own value is fine
    dv.add(f"{get_column_letter(flag_col)}2:{get_column_letter(flag_col)}5000")
    ws.add_data_validation(dv)


def angular_sep_arcsec(ra1, dec1, ra2, dec2):
    r1, d1, r2, d2 = map(math.radians, (ra1, dec1, ra2, dec2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 3600.0


def import_old_sheet(path, ws, cols):
    old = openpyxl.load_workbook(path, data_only=True, read_only=True).worksheets[0]
    rows = list(old.iter_rows(values_only=True))
    head = {str(v).strip().upper(): i for i, v in enumerate(rows[0]) if v is not None}
    if "RA" not in head or "DEC" not in head:
        print(f"--import-from: no RA/DEC header in {path}; nothing imported")
        return
    mine = []
    for r in range(2, ws.max_row + 1):
        ra, dec = ws.cell(r, cols["RA"]).value, ws.cell(r, cols["DEC"]).value
        if isinstance(ra, (int, float)) and isinstance(dec, (int, float)):
            mine.append((r, float(ra), float(dec)))
    n_match = 0
    unmatched = []
    for old_row in rows[1:]:
        ra, dec = old_row[head["RA"]], old_row[head["DEC"]]
        if not isinstance(ra, (int, float)) or not isinstance(dec, (int, float)):
            continue
        best = min(mine, key=lambda m: angular_sep_arcsec(m[1], m[2], ra, dec), default=None)
        if best is None or angular_sep_arcsec(best[1], best[2], ra, dec) > 2.0:
            unmatched.append((ra, dec))
            continue
        n_match += 1
        r = best[0]
        if ws.cell(r, cols["TRACKED"]).value in (None, ""):
            ws.cell(r, cols["TRACKED"], "yes").font = FONT
        for name, old_name in (("FLAG(S)", "FLAG(S)"), ("GAIA?", "GAIA?"), ("COMMENTS", "COMMENTS")):
            if old_name in head and old_row[head[old_name]] not in (None, "") \
                    and ws.cell(r, cols[name]).value in (None, ""):
                ws.cell(r, cols[name], old_row[head[old_name]]).font = FONT
    print(f"Imported {path}: {n_match} rows matched (TRACKED=yes)"
          + (f"; {len(unmatched)} not on the page: {unmatched}" if unmatched else ""))


def main():
    args = parse_args()
    if args.import_from and not os.path.exists(args.import_from):
        sys.exit(f"--import-from: {args.import_from} not found; nothing changed.")
    candidates = read_candidates(args)
    today = date.today().isoformat()

    if os.path.exists(args.workbook):
        with warnings.catch_warnings():
            # Excel's form of the drop-down; it is rebuilt below.
            warnings.filterwarnings("ignore", message="Data Validation extension")
            try:
                wb = openpyxl.load_workbook(args.workbook)
            except PermissionError:
                sys.exit(f"Could not open {args.workbook}: close it in Excel and run again.")
        ws = wb[SHEET] if SHEET in wb.sheetnames else wb.worksheets[0]
        cols = header_map(ws)
        for old_name, new_name in RENAMED.items():  # automatic columns renamed since
            if old_name in cols and new_name not in cols:
                ws.cell(row=1, column=cols[old_name], value=new_name)
                cols[new_name] = cols.pop(old_name)
        for name in LAYOUT:  # a column deleted or never there: add it at the end
            if name not in cols:
                col = ws.max_column + 1
                cell = ws.cell(row=1, column=col, value=name)
                cell.font = HEAD_FONT
                cell.fill = MANUAL_FILL if name in MANUAL else AUTO_FILL
                ws.column_dimensions[get_column_letter(col)].width = WIDTHS.get(name, 12)
                cols[name] = col
        created = False
    else:
        wb = new_workbook()
        ws = wb[SHEET]
        cols = header_map(ws)
        created = True
    set_flag_dropdown(ws, cols["FLAG(S)"], flag_choices(wb))

    rows_by_key = {}
    for r in range(2, ws.max_row + 1):
        key = ws.cell(r, cols["KEY"]).value
        if key:
            rows_by_key[str(key)] = r

    def sort_key(row):
        return (as_number(row.get("sector")) or 0, row.get("orbit", ""),
                as_number(row.get("rms_date")) or 0, row.get("cam_ccd", ""), row.get("peak_time", ""))

    seen = set()
    n_new = n_updated = 0
    next_row = max([ws.max_row] + list(rows_by_key.values())) + 1
    for row in sorted(candidates, key=sort_key):
        values, links = auto_values(row, args.page_url, args.aladin_host)
        key = values["KEY"]
        if key in seen:
            continue
        seen.add(key)
        if key in rows_by_key:
            r = rows_by_key[key]
            n_updated += 1
        else:
            r = next_row
            next_row += 1
            rows_by_key[key] = r
            n_new += 1
        for name, value in values.items():
            cell = ws.cell(row=r, column=cols[name])
            cell.value = value
            cell.font = LINK_FONT if name in links else FONT
            cell.hyperlink = links.get(name)
            if name in ("RA", "DEC"):
                cell.number_format = "0.000000"

    n_gone = 0
    for key, r in rows_by_key.items():
        if key in seen:
            continue
        cell = ws.cell(row=r, column=cols["IN PIPELINE"])
        if not str(cell.value or "").startswith("no"):
            cell.value = f"no (since {today})"
            cell.font = FONT
            n_gone += 1

    last_col = get_column_letter(ws.max_column)
    ws.auto_filter.ref = f"A1:{last_col}{max(ws.max_row, 2)}"

    if args.import_from:
        import_old_sheet(args.import_from, ws, cols)

    if not created:
        backup = re.sub(r"\.xlsx$", "", args.workbook) + ".backup.xlsx"
        shutil.copy2(args.workbook, backup)
    try:
        wb.save(args.workbook)
    except PermissionError:
        sys.exit(f"Could not write {args.workbook}: close it in Excel and run again.")
    print(f"{'Created' if created else 'Updated'} {args.workbook}: {n_new} new candidates, "
          f"{n_updated} refreshed" + (f", {n_gone} no longer in the pipeline" if n_gone else ""))


if __name__ == "__main__":
    main()
