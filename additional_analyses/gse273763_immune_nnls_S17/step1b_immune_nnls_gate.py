# step1b_immune_nnls_gate.py ----
# S17 follow-up: correlation p values + NNLS B-cell proxy (same method as the
# cross-deconvolution analysis: GSE131882 ten-type reference + 422 markers).
# Reads and writes under results/aux/4_new_cohort/ like the R step (step1);
# both calibers are computed from the raw-count matrix M (log2CPM primary,
# DESeq2 median-of-ratios sensitivity).
import gzip
import os

import numpy as np
import pandas as pd
from scipy.optimize import nnls
from scipy.stats import mannwhitneyu, spearmanr

BASE = os.path.dirname(os.path.abspath(__file__))
REF = os.path.join(BASE, "..", "2_cross_deconv")
OUT = os.path.join("results", "aux", "4_new_cohort")
os.makedirs(OUT, exist_ok=True)

with gzip.open(os.path.join("data", "GSE273763", "GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz"), "rt",
               encoding="utf-8", errors="replace") as f:
    Mraw = pd.read_csv(f, sep="\t", index_col=0)
Mraw.columns = Mraw.columns.str.replace(r"\s+", "", regex=True)
Mraw.index = Mraw.index.astype(str).str.upper()
Mraw = Mraw.loc[~Mraw.index.duplicated(keep="first")]


def norm_mor(df):
    g = df[df.gt(0).all(axis=1)]
    ref0 = np.exp(np.log(g).mean(axis=1))
    size = g.div(ref0, axis=0).median(axis=0)
    return np.log2(df.div(size, axis=1) + 1)


CAL = {"log2CPM": np.log2(Mraw.div(Mraw.sum(axis=0), axis=1) * 1e6 + 1),
       "medianRatio": norm_mor(Mraw)}

# ---- ssGSEA correlation p values (per-sample scores exported by the R step) ----
rows = []
for tag in ("log2CPM", "medianRatio"):
    ss = pd.read_csv(os.path.join(OUT, f"gse273763_ssgsea_{tag}.csv"))
    M = CAL[tag]
    pdk2 = M.loc["PDK2"]
    pdk2.index = M.columns
    ss = ss.set_index("sample").loc[M.columns]
    is_dn = (ss["group"] == "DKD").values
    for cell in ("Macrophages", "B_cells", "T_cells", "Th2_cells"):
        for label, mask in (("all", np.ones(len(ss), bool)), ("DN_only", is_dn)):
            r, p = spearmanr(pdk2.values[mask], ss[cell].values[mask])
            rows.append(dict(caliber=tag, cell=cell, scope=label, rho=round(r, 3), p=round(p, 6)))
cor = pd.DataFrame(rows)
cor.to_csv(os.path.join(OUT, "gse273763_pdk_corr_pvalues.csv"), index=False)
print("== PDK2 x ssGSEA cells (with p) ==")
print(cor.to_string(index=False))

# ---- NNLS B-cell proxy (same method as the cross-deconvolution analysis) ----
ref = pd.read_csv(os.path.join(REF, "ref_signature_marker_linear.csv"), index_col=0)
mk = list(ref.index)


def zscore(df):
    mu = df.mean(axis=1)
    sd = df.std(axis=1, ddof=0).replace(0, np.nan)
    return df.sub(mu, axis=0).div(sd, axis=0).dropna()


ref_z = zscore(ref)
grp = pd.Series(["DKD" if ("DKD" in c) else "Donor" for c in Mraw.columns], index=Mraw.columns)
nrows = []
for tag, E in (("log2CPM", CAL["log2CPM"]), ("medianRatio", CAL["medianRatio"])):
    hit = [g for g in set(mk + ["PDK2", "PDK4"]) if g in E.index]
    sub = E.loc[hit]
    ez = zscore(sub)
    genes = ref_z.index.intersection(ez.index)
    R = ref_z.loc[genes, :].values
    fr = {}
    for s in ez.columns:
        coef, _ = nnls(R, ez.loc[genes, s].values)
        fr[s] = coef / coef.sum() if coef.sum() > 0 else np.full(ref.shape[1], np.nan)
    F = pd.DataFrame(fr, index=ref.columns).T
    F["group"] = grp.values
    F.to_csv(os.path.join(OUT, f"gse273763_nnls_fractions_{tag}.csv"))
    isd = (F["group"] == "DKD").values
    u = mannwhitneyu(F["B"][isd], F["B"][~isd], alternative="two-sided")
    r_all, p_all = spearmanr(sub.loc["PDK2"].values, F["B"].values)
    r_dn, p_dn = spearmanr(sub.loc["PDK2"].values[isd], F["B"].values[isd])
    nrows.append(dict(caliber=tag, B_median_DN=round(F["B"][isd].median(), 4), B_median_Ctrl=round(F["B"][~isd].median(), 4),
                      B_p=u.pvalue, PDK2xB_rho=round(r_all, 3), PDK2xB_p=round(p_all, 6),
                      PDK2xB_DN_rho=round(r_dn, 3), PDK2xB_DN_p=round(p_dn, 6)))
nn = pd.DataFrame(nrows)
nn.to_csv(os.path.join(OUT, "gse273763_nnls_B_proxy.csv"), index=False)
print("\n== NNLS B-cell proxy (same method, ten-type reference) ==")
print(nn.to_string(index=False))

# ---- Summary under the primary (log2CPM) caliber ----
pri = cor[(cor.caliber == "log2CPM")]
mac_pri = pri[(pri.cell == "Macrophages") & (pri.scope == "all")].iloc[0]
mac_up = (mac_pri.rho < 0)
tests = pd.read_csv(os.path.join(OUT, "gse273763_immune_tests_log2CPM.csv"))
mac_bh = tests[tests.cell == "Macrophages"].iloc[0]
gate_primary = (mac_bh["direction"] == "up") and (mac_bh["p.adj_BH18"] < 0.05) and mac_up and (mac_pri.p < 0.05)
sens = cor[(cor.caliber == "medianRatio")]
mac_sens = sens[(sens.cell == "Macrophages") & (sens.scope == "all")].iloc[0]
tests_s = pd.read_csv(os.path.join(OUT, "gse273763_immune_tests_medianRatio.csv"))
mac_bh_s = tests_s[tests_s.cell == "Macrophages"].iloc[0]
gate_sens = (mac_bh_s["direction"] == "up") and (mac_bh_s["p.adj_BH18"] < 0.05) and (mac_sens.rho < 0) and (mac_sens.p < 0.05)
print("\n== Summary by normalization ==")
print(f"Macrophage direction and BH-adjusted P: log2CPM p.adj={mac_bh['p.adj_BH18']:.4g} direction={mac_bh['direction']} | medianRatio p.adj={mac_bh_s['p.adj_BH18']:.4g} direction={mac_bh_s['direction']}")
print(f"Primary caliber (all-sample PDK2 x macrophage rho<0 & p<0.05): log2CPM rho={mac_pri.rho} p={mac_pri.p} -> {'pass' if gate_primary else 'not passed'}")
print(f"(sensitivity caliber, same criteria: medianRatio rho={mac_sens.rho} p={mac_sens.p} -> {'pass' if gate_sens else 'not passed'})")
print("Calibers share one matrix M; ssGSEA is rank-based within samples, so the DN-up macrophage shift is normalization-invariant by construction.")
