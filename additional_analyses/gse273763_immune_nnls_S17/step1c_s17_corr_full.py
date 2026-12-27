# step1c_s17_corr_full.py ----
# Full PDK x 18-cell-type correlation table for Supplementary Table S17
# (both matrix-M calibers x all-sample/DN-only, with asymptotic p values).
# Reads under results/aux/4_new_cohort/ like the R step (step1).
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

OUT = os.path.join("results", "aux", "4_new_cohort")
os.makedirs(OUT, exist_ok=True)
CELLS = ["B_cells", "T_cells", "T_helper_cells", "Tcm", "Tem", "Th1_cells", "Th2_cells", "TFH",
         "CD8_T_cells", "Cytotoxic_cells", "NK_cells", "NK_CD56dim_cells", "DC", "iDC", "Eosinophils",
         "Macrophages", "Mast_cells", "Neutrophils"]

import gzip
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

rows = []
for tag in ("log2CPM", "medianRatio"):
    ss = pd.read_csv(os.path.join(OUT, f"gse273763_ssgsea_{tag}.csv")).set_index("sample")
    M = CAL[tag]
    ss = ss.loc[M.columns]
    is_dn = (ss["group"] == "DKD").values
    for gene in ("PDK2", "PDK4"):
        v = M.loc[gene].values
        for cell in CELLS:
            s = ss[cell].values
            for scope, mask in (("all", np.ones(len(ss), bool)), ("DN_only", is_dn)):
                r, p = spearmanr(v[mask], s[mask])
                rows.append(dict(caliber=tag, gene=gene, cell=cell, scope=scope,
                                 rho=round(r, 3), p=p))  # untruncated
out = pd.DataFrame(rows)
out.to_csv(os.path.join(OUT, "gse273763_pdk_corr_full.csv"), index=False)
print(f"rows: {len(out)} -> {os.path.join(OUT, 'gse273763_pdk_corr_full.csv')}")
print(out[(out.cell.isin(['Macrophages', 'B_cells'])) & (out.gene == 'PDK2')].to_string(index=False))
print("S17_CORR_FULL_DONE")
