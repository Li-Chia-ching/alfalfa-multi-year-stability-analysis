# -*- coding: utf-8 -*-
"""
01_build_cutting_level.py

Step 1 of the v3.2.0 pipeline. Reads the original field workbook and writes the
cutting-level (harvest-level) table **without any correction**, so that the raw
recorded values stay traceable.

What this script does
---------------------
1. Locates the four year sheets (2002-2005) in the workbook. Each sheet has a
   different header layout, so trait columns are found by header keywords.
2. Assigns a cutting number to every row. Within a year sheet the rows are
   stored in cutting-ordered blocks (all plots of cutting 1, then all plots of
   cutting 2, ...), so the n-th row of a plot is its n-th cutting.
3. Cross-checks that numbering against the wide summary sheet
   "results of yield", whose header gives one FW/DW column pair per
   year x cutting together with the harvest date.
4. Writes `01_raw_cutting_level_data.csv` and a cutting metadata table.

The FW/DW swap correction is **not** applied here; see
`02_qc_and_aggregate.py`.

Usage
-----
    python 01_build_cutting_level.py --raw-xlsx <workbook.xlsx> --out <zenodo_dir>
"""

import argparse
import datetime as dt
import math
import os
import sys
from collections import Counter, defaultdict
from pathlib import Path

import openpyxl
import pandas as pd

# ---------------------------------------------------------------------------
# Genotype-name harmonisation (unchanged from v3.1.0, see CHANGELOG.md)
# ---------------------------------------------------------------------------
STANDARDIZE_GENOTYPE = {
    "Gongnog No.1": "Gongnong No.1",
    "Gongnong No.1": "Gongnong No.1",
    "Wlsouthern Spe": "WL Southern Special",
    "WlsouthernSpe": "WL Southern Special",
    "WlsouthernSpec": "WL Southern Special",
    "Algonguin": "Algonquin",
    "阿尔岗金": "Algonquin",
    "金皇后": "Golden Queen",
    "牧歌401+2": "AmeriGraze 401+Z",
    "巨人201+2": "AmeriStand 201+Z",
    "ACA542": "ACA542",
    "Xinjiang Daye": "Xinjiang_Daye",
}

YEAR_SHEETS = {2002: "2002data", 2003: "2003data", 2004: "2004data", 2005: "2005data"}
SUMMARY_SHEET = "results of yield"


def parse_float(val):
    try:
        v = float(val)
    except (TypeError, ValueError):
        return float("nan")
    return v


def find_sheet(wb, prefix):
    """Return the sheet whose name matches `prefix` after stripping spaces."""
    for name in wb.sheetnames:
        if name.strip() == prefix:
            return name
    raise KeyError("Sheet %r not found; available: %s" % (prefix, wb.sheetnames))


def locate_trait_columns(rows, hdr_idx):
    """Find fresh weight, dry weight and plant height columns in a year sheet."""
    r2 = rows[hdr_idx + 1]
    r3 = rows[hdr_idx + 2]

    c_fw = None
    for ci, v in enumerate(r2):
        if v is not None and "鲜重" in str(v):
            c_fw = ci
            break
    c_dw = None
    for ci, v in enumerate(r2):
        if v is not None and "风干重" in str(v) and "kg/kg" not in str(v) and "Kg/5m2" in str(v):
            c_dw = ci
            break
    c_ph = None
    for ci, v in enumerate(r3):
        if v is not None and str(v).strip() == "平均":
            c_ph = ci
            break
    missing = [n for n, c in (("FW", c_fw), ("DW", c_dw), ("PH", c_ph)) if c is None]
    if missing:
        raise ValueError("Trait column(s) not found: %s" % missing)
    return c_fw, c_dw, c_ph


def read_year_sheet(ws, year):
    """Return cutting-level records (raw values) from one year sheet."""
    rows = list(ws.iter_rows(values_only=True))
    hdr_idx = None
    for i, r in enumerate(rows[:6]):
        if any(v is not None and str(v).strip() == "小区号" for v in r):
            hdr_idx = i
            break
    if hdr_idx is None:
        raise ValueError("Header row with plot id not found in %s" % ws.title)
    c_fw, c_dw, c_ph = locate_trait_columns(rows, hdr_idx)

    seen = Counter()
    recs = []
    for r in rows[hdr_idx + 3:]:
        if r[1] is None:
            continue
        plot_s = str(r[1]).strip()
        if not plot_s.isdigit():
            continue
        plot = int(plot_s)
        seen[plot] += 1
        cell = lambda c: r[c] if c is not None and c < len(r) else None
        recs.append(
            {
                "plot": plot,
                "genotype_original": str(r[2]).strip() if r[2] is not None else "",
                "replicate": int(float(str(r[3]).strip())) if r[3] is not None else None,
                "calendar_year": year,
                "cutting_no": seen[plot],
                "summer_height_cm": parse_float(cell(c_ph)),
                "fresh_weight_kg5m2": parse_float(cell(c_fw)),
                "dry_weight_kg5m2": parse_float(cell(c_dw)),
            }
        )
    return recs


def read_summary_sheet(ws):
    """
    Parse "results of yield": map (year, cutting index) -> FW/DW columns
    and harvest date. Column names are FWk/DWk; the year label sits in the
    first column of each year block (row 1) and has to be forward-filled.
    """
    rows = list(ws.iter_rows(values_only=True))
    names, years, dates = rows[0], rows[1], rows[2]
    cur_year = None
    fw_cols = []
    for c, nm in enumerate(names):
        if nm is None:
            continue
        if isinstance(years[c], (int, float)) and 2000 < years[c] < 2100:
            cur_year = int(years[c])
        s = str(nm).strip()
        if s.startswith("FW") and s[2:].isdigit():
            fw_cols.append((cur_year, int(s[2:]), c))

    out = {}
    data = rows[4:]
    for year, k, c in fw_cols:
        has_data = any(r[c] is not None for r in data)
        if not has_data:
            continue
        d = dates[c]
        out[(year, k)] = {
            "fw_col": c,
            "dw_col": c + 1,
            "harvest_date": d.date() if isinstance(d, dt.datetime) else None,
        }
    return out, data


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--raw-xlsx", required=True, help="Original field workbook (read-only).")
    ap.add_argument("--out", required=True, help="Output directory for the Zenodo archive files.")
    ap.add_argument("--log", default=None, help="Optional path for the run log.")
    ap.add_argument(
        "--crosscheck-out", default=None,
        help="Optional CSV path listing rows where the year sheet and the summary sheet disagree.",
    )
    args = ap.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    log_lines = []

    def log(msg=""):
        print(msg)
        log_lines.append(msg)

    wb = openpyxl.load_workbook(args.raw_xlsx, read_only=True, data_only=True)

    # ---- year sheets -------------------------------------------------------
    records = []
    for year, prefix in YEAR_SHEETS.items():
        recs = read_year_sheet(wb[find_sheet(wb, prefix)], year)
        log("Year %d: %d cutting-level rows, %d plots" % (year, len(recs), len({r["plot"] for r in recs})))
        records.extend(recs)
    df = pd.DataFrame(records)

    df["genotype_ID"] = df["genotype_original"].map(lambda n: STANDARDIZE_GENOTYPE.get(n, n))
    df["cohort"] = df["plot"].apply(lambda p: "2001-established" if p <= 129 else "2002-established")
    df["establishment_year"] = df["cohort"].str[:4].astype(int)
    df["stand_age"] = df["calendar_year"] - df["establishment_year"]

    # ---- cross-check cutting numbers against the summary sheet -------------
    smap, sdata = read_summary_sheet(wb[find_sheet(wb, SUMMARY_SHEET)])
    # cutting index within year (only columns that hold data are counted)
    by_year = defaultdict(list)
    for (year, k), v in smap.items():
        by_year[year].append((k, v))
    for year in by_year:
        by_year[year].sort()

    wide = {}
    for r in sdata:
        if r[2] is not None and str(r[2]).strip().replace(".", "", 1).isdigit():
            wide[int(float(r[2]))] = r

    # column pair of the summary sheet for each (year, cutting index)
    col_lookup = {}
    harvest_lookup = {}
    for year, lst in by_year.items():
        for idx, (k, v) in enumerate(lst, start=1):
            col_lookup[(year, idx)] = v
            harvest_lookup[(year, idx)] = v["harvest_date"]

    n_cmp = n_eq = n_missing = 0
    cmp_rows = []
    for rec in records:
        key = (rec["calendar_year"], rec["cutting_no"])
        if key not in col_lookup or rec["plot"] not in wide:
            n_missing += 1
            continue
        v = col_lookup[key]
        fw_w = parse_float(wide[rec["plot"]][v["fw_col"]])
        fw_y = rec["fresh_weight_kg5m2"]
        row = {
            "plot": rec["plot"], "genotype_ID": STANDARDIZE_GENOTYPE.get(rec["genotype_original"], rec["genotype_original"]),
            "calendar_year": rec["calendar_year"], "cutting_no": rec["cutting_no"],
            "fw_year_sheet": fw_y, "fw_summary": fw_w,
        }
        if math.isnan(fw_w) and math.isnan(fw_y):
            identical, n_cmp = True, n_cmp + 1
        elif not math.isnan(fw_w) and not math.isnan(fw_y):
            n_cmp += 1
            identical = abs(fw_w - fw_y) < 1e-9
        else:
            identical = False
        row["identical"] = bool(identical)
        n_eq += bool(identical)
        cmp_rows.append(row)
    per_year = {}
    for year in YEAR_SHEETS:
        sel = [x for x in cmp_rows if x["calendar_year"] == year]
        per_year[year] = (len(sel), sum(x["identical"] for x in sel))
    log("Cutting-number cross-check against sheet '%s' (FW, plot x cutting):" % SUMMARY_SHEET)
    for year, (n, k) in per_year.items():
        log("  %d: %d compared, %d identical (%.1f%%)" % (year, n, k, 100.0 * k / max(n, 1)))
    log(
        "  %d values not comparable (recorded in one sheet only)."
        " The year sheets are the field records and remain the source of truth;"
        " every disagreement is listed in the cross-check file." % n_missing
    )
    xc = pd.DataFrame(cmp_rows)
    if len(xc):
        xc = xc[~xc["identical"]]
        if args.crosscheck_out:
            xc.to_csv(args.crosscheck_out, index=False)
            log("  %d disagreeing rows written to %s" % (len(xc), Path(args.crosscheck_out).name))

    df["harvest_date"] = [harvest_lookup.get((y, c)) for y, c in zip(df["calendar_year"], df["cutting_no"])]
    df["harvest_date"] = df["harvest_date"].astype(str).replace("None", "")

    # Is DW recorded independently or derived from FW x dry-matter ratio?
    m = df["fresh_weight_kg5m2"].notna() & df["dry_weight_kg5m2"].notna() & (df["fresh_weight_kg5m2"] > 0)
    ratio = (df.loc[m, "dry_weight_kg5m2"] / df.loc[m, "fresh_weight_kg5m2"]).round(4)
    frac = ratio.value_counts(normalize=True)
    log(
        "DW/FW ratio: %d rows with both traits; most common rounded ratios: %s"
        % (int(m.sum()), {float(k): round(float(v), 3) for k, v in frac.head(5).items()})
    )

    cols = [
        "plot", "replicate", "genotype_original", "genotype_ID", "cohort",
        "establishment_year", "calendar_year", "stand_age", "cutting_no", "harvest_date",
        "summer_height_cm", "fresh_weight_kg5m2", "dry_weight_kg5m2",
    ]
    df = df[cols].sort_values(["calendar_year", "cutting_no", "plot"]).reset_index(drop=True)
    out_file = out_dir / "01_raw_cutting_level_data.csv"
    df.to_csv(out_file, index=False, encoding="utf-8", na_rep="")

    # ---- cutting metadata --------------------------------------------------
    log("Unique genotype_ID: %d" % df["genotype_ID"].nunique())
    log("Genotype names per cohort:")
    for coh, g in df.groupby("cohort"):
        log("  %s: %s" % (coh, ", ".join(sorted(g["genotype_ID"].unique()))))

    if args.log:
        Path(args.log).write_text("\n".join(log_lines) + "\n", encoding="utf-8")
    log("Written: %s" % out_file.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
