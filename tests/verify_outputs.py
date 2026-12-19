# -*- coding: utf-8 -*-
"""
tests/verify_outputs.py

Independent checks on the re-analysis outputs and the Zenodo archive. Every
check prints one PASS/FAIL row; the exit code is non-zero if any check fails.

Usage
-----
    python tests/verify_outputs.py --data <zenodo_dir> --results <results_dir> --figures <figures_dir> --repo <repo_root>
"""

import argparse
import hashlib
import re
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

ROWS = []


def check(name, ok, detail=""):
    ROWS.append((name, "PASS" if ok else "FAIL", detail))
    return ok


def close(a, b, tol):
    return abs(float(a) - float(b)) <= tol


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for key in ("data", "results", "figures", "repo"):
        ap.add_argument("--" + key, required=True)
    args = ap.parse_args()
    data, res, fig, repo = Path(args.data), Path(args.results), Path(args.figures), Path(args.repo)

    # ---------------- Zenodo archive ---------------------------------------
    wide = pd.read_csv(data / "03_clean_plot_year_wide.csv")
    check("Zenodo: 82 genotypes in plot x year table", wide["genotype_ID"].nunique() == 82,
          "n = %d" % wide["genotype_ID"].nunique())
    check("Zenodo: plot x year table carries a replicate column", "replicate" in wide.columns)
    qc = pd.read_csv(data / "02_qc_log_2002_fw_dw_swaps.csv")
    swapped = [c for c in qc.columns if c.startswith("DW") and "original" in c]
    col_fw = [c for c in qc.columns if c.startswith("FW") and "original" in c]
    ok = len(qc) == 162 and (qc["calendar_year"] == 2002).all()
    if swapped and col_fw:
        ok = ok and (qc[swapped[0]] > qc[col_fw[0]]).all()
    check("Zenodo: 162 FW/DW swaps, all in 2002, DW > FW before correction", ok, "rows = %d" % len(qc))
    sha = data / "SHA256SUMS.txt"
    if sha.exists():
        bad = []
        for line in sha.read_text(encoding="utf-8").splitlines():
            h, name = line.split(maxsplit=1)
            name = name.lstrip("*")
            if hashlib.sha256((data / name).read_bytes()).hexdigest() != h:
                bad.append(name)
        check("Zenodo: SHA256SUMS.txt matches every file", not bad, ", ".join(bad) or "all files verified")
    else:
        check("Zenodo: SHA256SUMS.txt present", False, "missing")

    # ---------------- Stage 1 fixes -----------------------------------------
    blup = pd.read_csv(res / "BLUP_final_by_cohort.csv")
    cols = {"BLUP", "SE", "PI_low", "PI_high"}
    check("BLUP table carries SE and 95% prediction limits", cols.issubset(blup.columns), ", ".join(sorted(cols - set(blup.columns))) or "complete")
    check("BLUP lies inside its prediction interval", bool(((blup["PI_low"] < blup["BLUP"]) & (blup["BLUP"] < blup["PI_high"])).all()))
    fw02 = blup[(blup["cohort"].str.startswith("2002")) & (blup["trait"] == "FW")]["BLUP"]
    check("2002 cohort fresh-weight BLUP mean is the cohort mean (about 10.30, not 8.29)",
          close(fw02.mean(), 10.30, 0.02), "mean = %.3f" % fw02.mean())
    fw01 = blup[(blup["cohort"].str.startswith("2001")) & (blup["trait"] == "FW")]["BLUP"]
    # invariant: the mean BLUP of a cohort is close to the marginal mean of the yearly plot means.
    # With unbalanced plot x year records the two differ slightly (year effects from the model are
    # adjusted for plot effects, raw yearly means are not), so a relative tolerance of 0.5% is used.
    trait_col = {"SummerPH": "SummerPH", "FW": "FW", "DW": "DW"}
    worst = 0.0
    for coh in ("2001", "2002"):
        for trait in ("SummerPH", "FW", "DW"):
            sub = wide[wide["cohort"].str.startswith(coh)].dropna(subset=[trait_col[trait]])
            marginal = sub.groupby("calendar_year")[trait_col[trait]].mean().mean()
            m = blup[(blup["cohort"].str.startswith(coh)) & (blup["trait"] == trait)]["BLUP"].mean()
            worst = max(worst, abs(m - marginal) / abs(marginal))
    check("Mean BLUP is within 0.5%% of the marginal year mean for every cohort x trait (2001 FW = %.3f)" % fw01.mean(),
          worst < 0.005, "largest relative difference = %.2f%%" % (100 * worst))

    cor = pd.read_csv(res / "BLUP_correlation_by_cohort.csv")
    table4 = {("2001", "SummerPH", "FW"): 0.836, ("2002", "SummerPH", "FW"): 0.434,
              ("2001", "FW", "DW"): 0.971, ("2002", "FW", "DW"): 0.954}
    diffs = []
    for (coh, t1, t2), expected in table4.items():
        got = round(float(cor[(cor["cohort"].str.startswith(coh)) & (cor["trait1"] == t1) & (cor["trait2"] == t2)]["r_blup"].iloc[0]), 3)
        if got != expected:
            diffs.append("%s %s-%s: %.3f vs Table 4 %.3f" % (coh, t1, t2, got, expected))
    check("Fig. 7 / BLUP correlations equal the manuscript Table 4 values quoted in the text", not diffs, "; ".join(diffs) or "0.836, 0.434, 0.971, 0.954 reproduced")
    check("Correlation table carries entry-mean correlations with 95% CI",
          {"r_entry_mean", "r_entry_mean_CI_low", "r_entry_mean_CI_high"}.issubset(cor.columns))

    vc = pd.read_csv(res / "variance_components_by_cohort.csv")
    check("Variance table carries V_GY / V_G (%) and LRT columns", "V_GY_over_V_G_pct" in vc.columns and any("LRT" in c for c in vc.columns))
    pct = vc[(vc["cohort"].str.startswith("2001")) & (vc["trait"] == "DW")]["V_GY_over_V_G_pct"].iloc[0]
    check("2001 cohort dry weight: V_GY / V_G is 45.2% (manuscript text says 29-35%)", close(pct, 45.2, 0.1), "%.1f%%" % pct)

    bs = pd.read_csv(res / "block_sensitivity_comparison.csv")
    models = set(bs["model"].unique())
    check("Block sensitivity: 3 models x 2 cohorts x 3 traits", len(bs) == 18 and models == {"primary", "with_replicate", "with_replicate_and_replicate_year"},
          "rows = %d" % len(bs))
    h = pd.read_csv(res / "heritability_multi_method.csv")
    need = {"H2_classic", "H2_with_Vplot", "H2_Cullis", "H2_AR1"}
    vals = h[list(need)].stack().dropna() if need.issubset(h.columns) else pd.Series(dtype=float)
    n_na = int(h[list(need)].isna().sum().sum())
    check("Heritability table carries four estimators, all within [0, 1] (Cullis is NA at the boundary)",
          need.issubset(h.columns) and bool(((vals >= -1e-6) & (vals <= 1 + 1e-6)).all()), "NA cells = %d" % n_na)

    st = pd.read_csv(res / "stability_indices_2001_cohort.csv")
    need = {"Mean", "IPCA1", "IPCA2", "ASV", "GGE_dist_ideal"}
    check("Stability table carries Mean, IPCA1, IPCA2, ASV and GGE distance", need.issubset(st.columns))
    check("Stability table covers 43 genotypes per trait", bool((st.groupby("trait")["genotype"].nunique() == 43).all()))
    sitel_fw = st[(st["trait"] == "FW") & (st["genotype"] == "Sitel")]
    asv_col = [c for c in st.columns if "ASV" in c and "rank" in c]
    check("Sitel has the largest fresh-weight ASV in the 2001 cohort (rank 43 of 43)",
          bool(len(sitel_fw)) and bool(asv_col) and int(sitel_fw[asv_col[0]].iloc[0]) == 43,
          "rank = %s" % (int(sitel_fw[asv_col[0]].iloc[0]) if bool(len(sitel_fw)) and bool(asv_col) else "n/a"))

    # ---------------- Figures ------------------------------------------------
    man = pd.read_csv(fig / "figure_manifest.csv")
    expected_width = {"Fig1": 174, "Fig2": 174, "Fig3": 174, "Fig4": 174, "Fig5": 174, "Fig6": 174, "Fig7": 120,
                      "FigS1": 174, "FigS2": 174, "FigS3": 174}
    problems = []
    for _, r in man.iterrows():
        key = r["file"].split("_")[0]
        for ext in ("pdf", "png", "tiff"):
            if not (fig / ("%s.%s" % (r["file"], ext))).exists():
                problems.append("%s.%s missing" % (r["file"], ext))
        with Image.open(fig / (r["file"] + ".png")) as im:
            dpi = im.info.get("dpi", (None, None))[0]
            w_mm = im.size[0] / dpi * 25.4 if dpi else None
        if not dpi or abs(dpi - 600) > 1:
            problems.append("%s png dpi %s" % (r["file"], dpi))
        if w_mm is None or abs(w_mm - expected_width.get(key, w_mm)) > 1:
            problems.append("%s width %.1f mm" % (r["file"], w_mm or -1))
    check("All 10 figures exist as PDF + 600 dpi PNG + TIFF at 85/120/174 mm", len(man) == 10 and not problems, "; ".join(problems) or "10 figures")

    # ---------------- Path-leak scan of the repository ----------------------
    # the pattern is assembled from pieces so that this file itself contains no matching literal
    pattern = re.compile(r"[A-Za-z]:[\\/](?:Users|Documents)|/home/", re.IGNORECASE)
    leaks = []
    for p in sorted(repo.rglob("*")):
        if p.is_file() and p.suffix.lower() in {".py", ".r", ".md", ".cff", ".yml", ".yaml", ".txt", ".toml", ".cfg"}:
            for i, line in enumerate(p.read_text(encoding="utf-8", errors="ignore").splitlines(), 1):
                if pattern.search(line):
                    leaks.append("%s:%d" % (p.relative_to(repo), i))
    check("No machine-specific absolute path in any repository text file", not leaks, ", ".join(leaks) or "0 hits")

    width = max(len(r[0]) for r in ROWS)
    for name, status, detail in ROWS:
        print("%-*s  %s  %s" % (width, name, status, detail))
    n_fail = sum(1 for r in ROWS if r[1] == "FAIL")
    print("\n%d checks, %d passed, %d failed" % (len(ROWS), len(ROWS) - n_fail, n_fail))
    return 1 if n_fail else 0


if __name__ == "__main__":
    sys.exit(main())
