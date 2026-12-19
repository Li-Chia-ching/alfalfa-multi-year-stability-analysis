# -*- coding: utf-8 -*-
"""
02_qc_and_aggregate.py

Step 2 of the v3.2.0 pipeline. Applies the documented quality-control correction
and aggregates the cutting-level table to the plot x year analysis table.

Quality control
---------------
In the 2002 field sheets the fresh-weight and dry-weight columns were entered in
reversed order for part of the records. Dry matter can never exceed fresh
mass, so a 2002 record with DW > FW is corrected by swapping the two values.
The rule is applied to 2002 only; every other year is checked and reported but
never modified.

Aggregation
-----------
Each plot x year cell is the **mean of its cutting-level records** (kg 5 m^-2
per cutting for FW and DW; cm per cutting for summer plant height). It is not
a seasonal total. The number of cuttings that entered each mean is stored in
the columns `n_cuttings_*`.

Outputs (Zenodo archive)
------------------------
02_qc_log_2002_fw_dw_swaps.csv   correction log, one row per corrected record
03_clean_plot_year_wide.csv      plot x year analysis table (includes replicate)
04_data_dictionary.csv           column description of the three data files

Outputs (results directory)
---------------------------
cutting_metadata_summary.csv     cuttings per cohort, year and plot

Usage
-----
    python 02_qc_and_aggregate.py --data <zenodo_dir> --results <results_dir>
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

TRAITS = {
    "summer_height_cm": "SummerPH",
    "fresh_weight_kg5m2": "FW",
    "dry_weight_kg5m2": "DW",
}
SWAP_YEAR = 2002


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="Directory holding 01_raw_cutting_level_data.csv.")
    ap.add_argument("--results", required=True, help="Results directory for the cutting metadata table.")
    ap.add_argument(
        "--compare-plot-year", default=None,
        help="Optional earlier plot x year table to compare with (regression check).",
    )
    args = ap.parse_args()

    data_dir, res_dir = Path(args.data), Path(args.results)
    res_dir.mkdir(parents=True, exist_ok=True)
    raw = pd.read_csv(data_dir / "01_raw_cutting_level_data.csv")
    print("Cutting-level rows: %d" % len(raw))

    fw, dw = "fresh_weight_kg5m2", "dry_weight_kg5m2"
    both = raw[fw].notna() & raw[dw].notna()

    # ---- checks in every year (no modification outside the swap year) ------
    print("Records with DW > FW, by year (information only):")
    print(raw.loc[both & (raw[dw] > raw[fw])].groupby("calendar_year").size().to_string())

    swap = both & (raw["calendar_year"] == SWAP_YEAR) & (raw[dw] > raw[fw])
    print("Records corrected in %d (DW > FW): %d" % (SWAP_YEAR, int(swap.sum())))

    qc = raw.loc[swap, ["plot", "replicate", "genotype_ID", "cohort", "calendar_year",
                        "cutting_no", "harvest_date", fw, dw]].copy()
    qc = qc.rename(columns={fw: "FW_original", dw: "DW_original"})
    qc["FW_corrected"] = qc["DW_original"]
    qc["DW_corrected"] = qc["FW_original"]
    qc["DW_over_FW_original"] = (qc["DW_original"] / qc["FW_original"]).round(4)
    qc["DW_over_FW_corrected"] = (qc["DW_corrected"] / qc["FW_corrected"]).round(4)
    qc["correction"] = "FW and DW swapped (DW > FW is physically impossible)"
    qc.to_csv(data_dir / "02_qc_log_2002_fw_dw_swaps.csv", index=False)

    clean = raw.copy()
    clean.loc[swap, fw] = raw.loc[swap, dw]
    clean.loc[swap, dw] = raw.loc[swap, fw]

    # ---- replicate must be unique within a plot ----------------------------
    n_rep = clean.groupby("plot")["replicate"].nunique()
    if (n_rep > 1).any():
        raise SystemExit("Plots with more than one replicate label: %s" % n_rep[n_rep > 1].index.tolist())

    # ---- aggregate: mean per cutting, plot x year ---------------------------
    keys = ["plot", "replicate", "genotype_ID", "cohort", "establishment_year",
            "calendar_year", "stand_age"]
    agg = clean.groupby(keys, dropna=False)[list(TRAITS)].mean()
    cnt = clean.groupby(keys, dropna=False)[list(TRAITS)].count()
    for src, dst in TRAITS.items():
        agg = agg.rename(columns={src: dst})
        agg["n_cuttings_" + dst] = cnt[src].astype(int)
    agg = agg.reset_index()
    agg = agg.rename(columns={"replicate": "replicate"})[
        ["plot", "replicate", "genotype_ID", "cohort", "establishment_year", "calendar_year",
         "stand_age", "SummerPH", "FW", "DW", "n_cuttings_SummerPH", "n_cuttings_FW", "n_cuttings_DW"]
    ]
    agg.to_csv(data_dir / "03_clean_plot_year_wide.csv", index=False, na_rep="")
    print("Plot x year rows: %d; genotypes: %d" % (len(agg), agg["genotype_ID"].nunique()))

    # ---- cutting metadata --------------------------------------------------
    rows = []
    for (coh, year), g in clean.groupby(["cohort", "calendar_year"], sort=True):
        per_plot = g.groupby("plot")["cutting_no"].max()
        n_plots = int((per_plot > 0).sum())
        n_fw = g.groupby("plot")[fw].count()
        dates = sorted(d for d in g["harvest_date"].dropna().unique() if d)
        rows.append(
            {
                "cohort": coh,
                "calendar_year": year,
                "stand_age": int(year - int(coh[:4])),
                "n_plots_in_cohort": int(per_plot.shape[0]),
                "n_cutting_rows": int(len(g)),
                "cuttings_per_plot_min": int(per_plot.min()),
                "cuttings_per_plot_mode": int(per_plot.mode().iloc[0]),
                "cuttings_per_plot_max": int(per_plot.max()),
                "n_plots_with_FW": int((n_fw > 0).sum()),
                "harvest_dates": "; ".join(dates),
                "biomass_unit": "kg 5 m-2 per cutting (plot x year value = mean per cutting)",
            }
        )
    meta = pd.DataFrame(rows)
    meta.to_csv(res_dir / "cutting_metadata_summary.csv", index=False)
    print("\nCutting metadata:")
    print(meta.drop(columns=["harvest_dates", "biomass_unit"]).to_string(index=False))

    # ---- optional regression check against an earlier table ----------------
    if args.compare_plot_year:
        old = pd.read_csv(args.compare_plot_year)
        m = agg.merge(old, on=["plot", "calendar_year"], suffixes=("", "_old"))
        print("\nRegression check against %s: %d shared plot x year cells" % (Path(args.compare_plot_year).name, len(m)))
        for t in ("SummerPH", "FW", "DW"):
            a, b = m[t], m[t + "_old"]
            ok = a.notna() & b.notna()
            print("  %s: %d shared values, max |difference| = %.2e, missing-pattern differences = %d"
                  % (t, int(ok.sum()), float((a[ok] - b[ok]).abs().max()), int((a.isna() != b.isna()).sum())))

    # ---- data dictionary ---------------------------------------------------
    dd = []

    def describe(file, col, meaning, unit, missing, values):
        dd.append({"file": file, "column": col, "description": meaning, "unit": unit,
                   "missing_value_encoding": missing, "range_or_levels": values})

    f1, f2, f3 = "01_raw_cutting_level_data.csv", "02_qc_log_2002_fw_dw_swaps.csv", "03_clean_plot_year_wide.csv"
    describe(f1, "plot", "Plot number (1-252); plots 1-129 belong to the 2001 cohort, 130-252 to the 2002 cohort", "id", "none", "1-252")
    describe(f1, "replicate", "Randomised complete block", "id", "none", "1, 2, 3")
    describe(f1, "genotype_original", "Genotype name as written in the field sheet", "text", "none", "see entries sheet of the field book")
    describe(f1, "genotype_ID", "Harmonised genotype identifier used in all analyses", "text", "none", "82 levels")
    describe(f1, "cohort", "Establishment cohort", "text", "none", "2001-established, 2002-established")
    describe(f1, "establishment_year", "Year of sowing", "year", "none", "2001, 2002")
    describe(f1, "calendar_year", "Year of measurement", "year", "none", "2002-2005")
    describe(f1, "stand_age", "calendar_year minus establishment_year", "years", "none", "0-4")
    describe(f1, "cutting_no", "Cutting number within the year (order of harvest)", "ordinal", "none", "1-4")
    describe(f1, "harvest_date", "Harvest date taken from the summary sheet of the field book", "date (ISO)", "empty", "see cutting_metadata_summary.csv")
    describe(f1, "summer_height_cm", "Summer plant height, mean of 10 plants per plot, raw value", "cm", "empty", "observed range")
    describe(f1, "fresh_weight_kg5m2", "Fresh weight per cutting, raw value (not corrected)", "kg 5 m-2", "empty", "observed range")
    describe(f1, "dry_weight_kg5m2", "Air-dry weight per cutting, raw value (not corrected)", "kg 5 m-2", "empty", "observed range")
    describe(f2, "FW_original / DW_original", "Values as recorded in the 2002 field sheet", "kg 5 m-2", "none", "DW_original > FW_original in every row")
    describe(f2, "FW_corrected / DW_corrected", "Values after swapping FW and DW", "kg 5 m-2", "none", "DW_corrected < FW_corrected in every row")
    describe(f2, "DW_over_FW_*", "Dry-matter fraction before and after correction", "ratio", "none", "0-1 after correction")
    describe(f3, "SummerPH", "Mean summer plant height per cutting in that plot and year", "cm per cutting", "empty", "observed range")
    describe(f3, "FW", "Mean fresh weight per cutting in that plot and year (not a seasonal total)", "kg 5 m-2 per cutting", "empty", "observed range")
    describe(f3, "DW", "Mean air-dry weight per cutting in that plot and year (not a seasonal total)", "kg 5 m-2 per cutting", "empty", "observed range")
    for t in ("SummerPH", "FW", "DW"):
        describe(f3, "n_cuttings_" + t, "Number of cutting records that entered the mean", "count", "0 when the trait is empty", "0-4")
    dd = pd.DataFrame(dd)
    rng = {
        "summer_height_cm": (clean["summer_height_cm"].min(), clean["summer_height_cm"].max()),
        "fresh_weight_kg5m2": (clean[fw].min(), clean[fw].max()),
        "dry_weight_kg5m2": (clean[dw].min(), clean[dw].max()),
    }
    for col, name in (("summer_height_cm", "SummerPH"), ("fresh_weight_kg5m2", "FW"), ("dry_weight_kg5m2", "DW")):
        lo, hi = rng[col]
        dd.loc[dd["column"].isin([col, name]), "range_or_levels"] = "%.3f-%.3f" % (lo, hi)
    dd.loc[dd["column"] == "stand_age", "range_or_levels"] = "%d-%d" % (clean["stand_age"].min(), clean["stand_age"].max())
    dd.to_csv(data_dir / "04_data_dictionary.csv", index=False)
    print("\nData dictionary rows: %d" % len(dd))
    return 0


if __name__ == "__main__":
    sys.exit(main())
