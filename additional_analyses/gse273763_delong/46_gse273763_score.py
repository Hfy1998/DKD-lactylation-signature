# 46_gse273763_score.py ----
# GSE273763 archived re-scoring of the separately deposited quantification
# matrix C (GSE273763_countsmatrix_controlandDKDkidney.txt.gz on GEO, kept
# locally as the renamed copy data/GSE273763/GSE273763_countsmatrix.txt.gz;
# Ensembl-keyed), symbolised by this folder's map_gse273763_symbols.R,
# which reads a staged copy of the same matrix under the run-time layout
# (results/aux/4_new_cohort/GSE273763_countsmatrix.txt.gz): an independent
# check run alongside the paper's primary caliber. The
# paper (09_validation.R / Table 2 / S18) scores the raw-count matrix M
# (GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz) as log2(CPM+1) with a
# DESeq2 median-of-ratios sensitivity; per 09_validation.R (GSE273763
# block, lines 73-76): "The separate quant matrix C
# (GSE273763_countsmatrix) is not used." The input
# (results/aux/4_new_cohort/GSE273763_counts_symbol.csv.gz, written by
# map_gse273763_symbols.R) and the output (GSE273763_counts_scoring.csv)
# are run-time staging files, not part of this archive; the paper's
# GSE273763 values (ESM_25 / Table S18) come from 09_validation.R on M and
# do not depend on this script. Checked 2026-12-28: no 4095 ceiling exists
# in either matrix (M 7/2,733,444 cells across 7 genes;
# C 63/1,279,782 across 63 genes; no within-gene piles); M's PDK4 max
# is exactly 4095 in one sample (next 3560); clipping that cell
# shifts the frozen-score AUC 0.669 -> 0.666.
import gzip
import os
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, spearmanr

OUT = os.path.join("results", "aux", "4_new_cohort")
BETA = {"intercept": 1.85980920226601, "PDK2": -1.76986785255571, "PDK4": -2.43689946449653}

with gzip.open(os.path.join(OUT, "GSE273763_counts_symbol.csv.gz"), "rt", encoding="utf-8", errors="replace") as f:
    df = pd.read_csv(f, sep=",", index_col=0)
df.index = df.index.astype(str).str.upper().str.strip()
cols = [str(c) for c in df.columns]
ph = pd.Series(["DKD" if "DKD" in c.upper() else "Donor" for c in cols], index=cols)
print("dim:", df.shape, "| groups:", dict(ph.value_counts()), "| index examples:", list(df.index[:3]))
if df.index.duplicated().any():
    mu = df.sum(axis=1)
    keep = df.index.to_series().groupby(df.index).apply(lambda i: i[np.argmax(mu.loc[i])])
    df = df.loc[keep.values]
    print("after duplicate-gene collapse:", df.shape)
num = df.select_dtypes(include=[np.number])
print("integer-count fraction: %.3f | max: %d | count of 4095 values: %d" % (
    (num.values == np.round(num.values)).mean(), num.values.max(), (num.values == 4095).sum()))

def norm_cpm(m):
    lib = m.sum(axis=0); lib[lib <= 0] = np.nan
    return np.log2(m.div(lib, axis=1) * 1e6 + 1)

def norm_mor(m):  # median-of-ratios, independent re-evaluation caliber: pre-normalized by
                 # library size with any-positive reference genes (09_validation.R uses the
                 # all-sample-positive, non-pre-normalized standard); output not in the tables
    lib = m.sum(axis=0); lib[lib <= 0] = np.nan
    g = m[m.sum(axis=1) > 0]
    ref = np.exp(np.log(g.div(lib, axis=1)).replace([np.inf, -np.inf], np.nan).median(axis=1))
    size = np.nanmedian(m.div(ref, axis=0), axis=0); size[size <= 0] = 1
    return np.log2(m.div(size, axis=1) + 1)

GENES = ["PDK2", "PDK4", "PTGS2", "NFE2L2"]
orient = {g: -1 for g in GENES}  # training-cohort orientation (all four genes downregulated in DN in training)
is_dn = (ph == "DKD").values

def auc_raw(score):
    u = mannwhitneyu(np.asarray(score)[is_dn], np.asarray(score)[~is_dn], alternative="two-sided")
    return u.statistic / (is_dn.sum() * (~is_dn).sum()), u.pvalue

all_rows = []
for tag, M in [("log2CPM", norm_cpm(num)), ("medianRatio", norm_mor(num))]:
    E = M.loc[[g for g in GENES if g in M.index]]
    Z = (E - E.mean(axis=1).values[:, None]) / E.std(axis=1, ddof=1).values[:, None]
    feats = {g: orient[g] * Z.loc[g] for g in Z.index}
    if {"PDK2", "PDK4"} <= set(feats):
        feats["PDK2/PDK4_signature"] = BETA["intercept"] + BETA["PDK2"] * Z.loc["PDK2"] + BETA["PDK4"] * Z.loc["PDK4"]
    if {"PTGS2", "NFE2L2"} <= set(feats):
        feats["PTGS2+NFE2L2_meanz"] = (feats["PTGS2"] + feats["NFE2L2"]) / 2
    for name, s in feats.items():
        a, p = auc_raw(s.values)
        all_rows.append(dict(norm=tag, feature=name, AUC_as_trained=round(a, 3),
                             AUC_oriented=round(max(a, 1 - a), 3), p=("%.3g" % p)))
    # proxy correlations
    sig = feats.get("PDK2/PDK4_signature")
    for label, genes in {"tubular": ["LRP2", "CUBN"], "fibrosis": ["COL1A1", "COL3A1"]}.items():
        hit = [g for g in genes if g in M.index]
        if len(hit) == 2 and sig is not None:
            proxy = M.loc[hit].mean(axis=0)
            r, pv = spearmanr(sig.values, proxy.values)
            all_rows.append(dict(norm=tag, feature=f"signature x {label}", AUC_as_trained=round(r, 3),
                                 AUC_oriented=np.nan, p=("%.3g" % pv)))
out = pd.DataFrame(all_rows)
out.to_csv(os.path.join(OUT, "GSE273763_counts_scoring.csv"), index=False)
print(out.to_string(index=False))
print("\nCOUNTS_REEVAL_DONE")
