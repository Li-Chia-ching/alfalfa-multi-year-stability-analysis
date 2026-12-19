# -*- coding: utf-8 -*-
"""
05_stability_indices.py

AMMI and GGE analyses of single-site temporal stability for the 2001 cohort
(43 genotypes with complete four-year records), v3.2.0.

Input : genotype-by-year entry means (results directory) and the cohort BLUPs
Output: stability_indices_2001_cohort.csv      one row per trait x genotype
        ammi_gge_variance_explained.csv        share of sum of squares per axis
        biplot_AMMI_coordinates.csv            plotting coordinates (AMMI)
        biplot_GGE_coordinates.csv             plotting coordinates (GGE, ATC view)

Definitions
-----------
Let X be the genotype x year matrix of entry means, with g = grand mean,
m_i = genotype mean and e_j = year mean.

AMMI. The interaction matrix is I = X - m_i - e_j + g. Its singular value
decomposition is I = sum_k s_k u_k v_k'. The IPCA score of genotype i on axis k
is s_k u_ik, so that the sum of squared genotype scores on axis k equals
SS(IPCA_k) = s_k^2.

ASV (AMMI stability value, Purchaseche et al. 2000), with the genotype scores
on the first two axes:
    ASV_i = sqrt( (SS(IPCA1) / SS(IPCA2)) * IPCA1_i^2 + IPCA2_i^2 )
A smaller ASV means a more stable genotype.

GGE. The year-centred matrix is Xc = X - e_j, decomposed as Xc = sum_k t_k p_k q_k'.
The biplot uses symmetrical scaling: genotype coordinate = sqrt(t_k) p_ik,
year coordinate = sqrt(t_k) q_jk, so that inner products reproduce Xc.
The average-environment axis (ATC abscissa) points from the origin to the mean
of the year coordinates. Coordinates are rotated so that this axis is
horizontal (A = along the axis, B = perpendicular to it). Following Yan & Kang
(2003), the ideal genotype lies on the abscissa at the largest projection
observed among the genotypes, A_max. Its distance is
    GGE_dist_ideal_i = sqrt( (A_i - A_max)^2 + B_i^2 )
The numerical value depends on the scaling convention; the ranking of
genotypes is the quantity to interpret.

Usage
-----
    python 05_stability_indices.py --data <zenodo_dir> --results <results_dir>
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd

COHORT = "2001-established"
TRAITS = ["SummerPH", "FW", "DW"]
N_AXES = 2
HIGHLIGHT = ["Sitel", "Xinjiang_Daye", "ACA542", "L33", "Algonquin"]


def ammi(X, names_g, names_y):
    g = X.mean()
    m = X.mean(axis=1, keepdims=True)
    e = X.mean(axis=0, keepdims=True)
    I = X - m - e + g
    U, s, Vt = np.linalg.svd(I, full_matrices=False)
    ss = s ** 2
    pct = 100 * ss / ss.sum()
    gscore = U[:, :N_AXES] * s[:N_AXES]          # genotype IPCA scores  (s_k u_ik)
    yscore = Vt[:N_AXES, :].T                     # unit-norm year scores   (v_jk)
    return dict(gscore=gscore, yscore=yscore, ss=ss, pct=pct, I=I)


def gge(X):
    Xc = X - X.mean(axis=0, keepdims=True)
    U, s, Vt = np.linalg.svd(Xc, full_matrices=False)
    ss = s ** 2
    pct = 100 * ss / ss.sum()
    root = np.sqrt(s[:N_AXES])
    gsym = U[:, :N_AXES] * root                  # sqrt(t_k) p_ik
    ysym = Vt[:N_AXES, :].T * root               # sqrt(t_k) q_jk
    # rotate so that the average-environment axis is horizontal
    avg = ysym.mean(axis=0)
    theta = np.arctan2(avg[1], avg[0])
    R = np.array([[np.cos(theta), np.sin(theta)], [-np.sin(theta), np.cos(theta)]])
    g_atc = gsym @ R.T
    y_atc = ysym @ R.T
    a_max = g_atc[:, 0].max()
    dist = np.sqrt((g_atc[:, 0] - a_max) ** 2 + g_atc[:, 1] ** 2)
    return dict(g=g_atc, y=y_atc, ss=ss, pct=pct, dist=dist, theta_deg=np.degrees(theta), a_max=a_max)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True, help="Zenodo directory (03_clean_plot_year_wide.csv).")
    ap.add_argument("--results", required=True, help="Results directory (input and output).")
    args = ap.parse_args()
    res = Path(args.results)

    d = pd.read_csv(Path(args.data) / "03_clean_plot_year_wide.csv")
    d = d[d["cohort"] == COHORT]
    blup = pd.read_csv(res / "BLUP_final_by_cohort.csv")
    blup = blup[blup["cohort"] == COHORT]

    rows, pct_rows, coords_ammi, coords_gge = [], [], [], []
    for trait in TRAITS:
        wide = d.pivot_table(index="genotype_ID", columns="calendar_year", values=trait, aggfunc="mean")
        wide = wide.dropna()
        names_g, names_y = list(wide.index), [str(c) for c in wide.columns]
        X = wide.to_numpy(dtype=float)

        a = ammi(X, names_g, names_y)
        gg = gge(X)
        ss1, ss2 = a["ss"][0], a["ss"][1]
        ip1, ip2 = a["gscore"][:, 0], a["gscore"][:, 1]
        asv = np.sqrt((ss1 / ss2) * ip1 ** 2 + ip2 ** 2)

        top_blup = set(blup[blup["trait"] == trait].nlargest(5, "BLUP")["genotype"])
        top_mean = set(pd.Series(X.mean(axis=1), index=names_g).nlargest(5).index)

        for i, name in enumerate(names_g):
            rows.append({
                "trait": trait, "genotype": name, "n_years": len(names_y),
                "Mean": X[i].mean(), "IPCA1": ip1[i], "IPCA2": ip2[i], "ASV": asv[i],
                "GGE_PC1": gg["g"][i, 0], "GGE_PC2": gg["g"][i, 1], "GGE_dist_ideal": gg["dist"][i],
                "top5_by_BLUP": name in top_blup, "top5_by_mean": name in top_mean,
                "shared_reference": name in ("L33", "Algonquin"),
            })
        for k in range(N_AXES):
            pct_rows.append({"trait": trait, "model": "AMMI", "axis": k + 1, "percent_SS": a["pct"][k]})
            pct_rows.append({"trait": trait, "model": "GGE", "axis": k + 1, "percent_SS": gg["pct"][k]})
        for i, name in enumerate(names_g):
            coords_ammi.append({"trait": trait, "type": "genotype", "label": name,
                                "x": ip1[i], "y": ip2[i], "Mean": X[i].mean()})
            coords_gge.append({"trait": trait, "type": "genotype", "label": name,
                               "x": gg["g"][i, 0], "y": gg["g"][i, 1], "Mean": X[i].mean()})
        for j, name in enumerate(names_y):
            # AMMI year points are drawn at the symmetrical scale sqrt(s_k) v_jk
            coords_ammi.append({"trait": trait, "type": "year", "label": name,
                                "x": np.sqrt(a["ss"][0]) * a["yscore"][j, 0],
                                "y": np.sqrt(a["ss"][1]) * a["yscore"][j, 1], "Mean": np.nan})
            coords_gge.append({"trait": trait, "type": "year", "label": name,
                               "x": gg["y"][j, 0], "y": gg["y"][j, 1], "Mean": np.nan})
        print("%-9s genotypes=%d years=%d | AMMI IPCA1/2 = %.1f / %.1f %% | GGE PC1/2 = %.1f / %.1f %%"
              % (trait, len(names_g), len(names_y), a["pct"][0], a["pct"][1], gg["pct"][0], gg["pct"][1]))

    stab = pd.DataFrame(rows)
    stab["rank_ASV"] = stab.groupby("trait")["ASV"].rank(method="min")
    stab["rank_GGE_dist"] = stab.groupby("trait")["GGE_dist_ideal"].rank(method="min")
    stab.to_csv(res / "stability_indices_2001_cohort.csv", index=False)
    pd.DataFrame(pct_rows).to_csv(res / "ammi_gge_variance_explained.csv", index=False)
    pd.DataFrame(coords_ammi).to_csv(res / "biplot_AMMI_coordinates.csv", index=False)
    pd.DataFrame(coords_gge).to_csv(res / "biplot_GGE_coordinates.csv", index=False)

    print("\nReference and top-five genotypes (by trait):")
    sel = stab[stab["genotype"].isin(HIGHLIGHT) | stab["top5_by_BLUP"] | stab["top5_by_mean"]]
    print(sel.sort_values(["trait", "rank_GGE_dist"])[
        ["trait", "genotype", "Mean", "IPCA1", "IPCA2", "ASV", "rank_ASV", "GGE_dist_ideal", "rank_GGE_dist",
         "top5_by_BLUP", "top5_by_mean", "shared_reference"]].round(3).to_string(index=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
