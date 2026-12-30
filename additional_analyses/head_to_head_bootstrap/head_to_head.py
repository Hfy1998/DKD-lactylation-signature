# head_to_head.py ----
# Head-to-head comparison: ref52 (PTGS2/NFE2L2) vs this signature, same cohorts and same preprocessing.
# Conventions:
#   - subgroup analyses (early/advanced) use full-cohort z: the whole cohort is z-standardized once, then samples are subset (as in the main pipeline; reproduces 0.963/1.000)
#   - the GSE104948 platform contexts are platform subsets of the pooled 17-sample matrix: z over all 17 samples first, then split by platform (the Table 2 convention; reproduces 1.000/1.000)
#   - both the as-trained raw AUC and the auto-oriented AUC (= max(A, 1-A), aligned with pROC direction='auto';
#     the direction-invariant value that Table 2 reports as a sensitivity analysis where the direction reverses)
#     are reported; contexts with reversed signature direction are flagged
#   - the Table2 column carries the main Table 2 value of the signature, i.e. the as-trained AUC
#     (GSE30528 glomeruli is tabulated as 0.094 with 0.906 as the direction-invariant sensitivity analysis)
#   - the paired bootstrap (signature vs PTGS2) is computed on as-trained AUCs, so the difference reads signature minus PTGS2 without orientation
#   - resamples with fewer than two cases or fewer than two controls are skipped; the number of resamples
#     that entered each interval is reported as B_valid (B = 2000 nominal)
#   - single genes oriented by training-cohort rank-AUC; mean-z pairs combined with the same orientation; PTGS2/NFE2L2 frozen logistic mirrors this pipeline
import numpy as np, pandas as pd, os
from scipy.stats import mannwhitneyu

BASE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "2_cross_deconv")
OUTD = os.path.dirname(os.path.abspath(__file__))
BETA = {"intercept": 1.85980920226601, "PDK2": -1.76986785255571, "PDK4": -2.43689946449653}
GENES = ["PDK2", "PDK4", "PTGS2", "NFE2L2"]

def load(coh):
    sub = pd.read_csv(os.path.join(BASE, f"bulk_{coh}_subset.csv"))
    ph = pd.read_csv(os.path.join(BASE, f"bulk_{coh}_pheno.csv"))
    expr = sub.set_index("gene"); expr = expr[~expr.index.duplicated(keep="first")]
    ph = ph.set_index("colname").loc[:, ["sample", "group"]]
    return expr[ph.index], ph

def zmat(e):
    return e.sub(e.mean(axis=1), axis=0).div(e.std(axis=1, ddof=1).replace(0, np.nan), axis=0)

def auc_raw(score, is_dn):
    u = mannwhitneyu(score[is_dn], score[~is_dn], alternative="two-sided")
    return u.statistic / (is_dn.sum() * (~is_dn).sum()), u.pvalue

def logistic_fit(X, y, iters=100):
    Xd = np.column_stack([np.ones(len(X)), X]); b = np.zeros(Xd.shape[1])
    for _ in range(iters):
        eta = np.clip(Xd @ b, -30, 30); p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p) + 1e-9
        g = Xd.T @ (y - p); H = (Xd * W[:, None]).T @ Xd + 1e-8 * np.eye(Xd.shape[1])
        step = np.linalg.solve(H, g); b += step
        if np.max(np.abs(step)) < 1e-10: break
    return b

# ---- Training cohort: orientation + PTGS2/NFE2L2 frozen logistic ----
e_tr, ph_tr = load("GSE96804")
Z_tr = zmat(e_tr.loc[GENES]); y_tr = (ph_tr["group"] != "Control").values.astype(int)
orient = {}
for g in GENES:
    a0, _ = auc_raw(Z_tr.loc[g].values, y_tr.astype(bool))
    orient[g] = 1 if a0 > 0.5 else -1
b_pair = logistic_fit(Z_tr.loc[["PTGS2", "NFE2L2"]].T.values, y_tr)
print("training orientation:", orient)
print("PTGS2/NFE2L2 frozen logistic: intercept=%.3f PTGS2=%.3f NFE2L2=%.3f" % tuple(b_pair))

CONTEXTS = [
    ("GSE96804_train",        "GSE96804",         None),
    ("GSE30528_glom",         "GSE30528",         None),
    ("GSE30529_tub",          "GSE30529",         None),
    ("GSE142025_allDN",       "GSE142025",        None),
    ("GSE142025_early",       "GSE142025",        "Early_DN"),
    ("GSE142025_advanced",    "GSE142025",        "Advanced_DN"),
    ("GSE104948_pooled",      "GSE104948_pooled", None),
    ("GSE104948_GPL22945",    "GSE104948_pooled", "PLATFORM:GSE104948_A"),
    ("GSE104948_GPL24120",    "GSE104948_pooled", "PLATFORM:GSE104948_B"),
]
TABLE2 = {"GSE30528_glom": 0.094, "GSE30529_tub": 0.650, "GSE142025_allDN": 0.992,
          "GSE142025_early": 0.963, "GSE142025_advanced": 1.000, "GSE104948_pooled": 1.000,
          "GSE104948_GPL22945": 1.000, "GSE104948_GPL24120": 1.000}

def platform_samples(tag):
    """Sample ids of one GSE104948 platform, read from that platform's extract (step1_extract.R)."""
    ph = pd.read_csv(os.path.join(BASE, f"bulk_{tag}_pheno.csv"))
    return set(ph["sample"].astype(str))

def restrict(Z, ph, subgrp):
    """Subsetting rule shared by the AUC matrix and the bootstrap: the z scores are always taken over the whole cohort first."""
    if subgrp and subgrp.startswith("PLATFORM:"):  # pooled 17-sample z, then split by platform (Table 2 convention)
        keep = ph["sample"].astype(str).isin(platform_samples(subgrp.split(":", 1)[1])).values
        return Z.loc[:, keep], ph[keep]
    if subgrp:  # full-cohort z (main-pipeline convention): z over the whole cohort first, then subset samples
        keep = ((ph["group"] == subgrp) | (ph["group"] == "Control")).values
        return Z.loc[:, keep], ph[keep]
    return Z, ph

cache = {}; rows = []
for ctx, coh, subgrp in CONTEXTS:
    if coh not in cache:
        e, ph = load(coh); cache[coh] = (zmat(e.loc[GENES]), ph)
    Z, ph = restrict(*cache[coh], subgrp)
    is_dn = (ph["group"] != "Control").values.astype(bool)
    feats = {
        "PDK2":              orient["PDK2"] * Z.loc["PDK2"],
        "PDK4":              orient["PDK4"] * Z.loc["PDK4"],
        "PTGS2":             orient["PTGS2"] * Z.loc["PTGS2"],
        "NFE2L2":            orient["NFE2L2"] * Z.loc["NFE2L2"],
        "PTGS2+NFE2L2_meanz": (orient["PTGS2"] * Z.loc["PTGS2"] + orient["NFE2L2"] * Z.loc["NFE2L2"]) / 2,
        "PTGS2+NFE2L2_frozen": b_pair[0] + b_pair[1] * Z.loc["PTGS2"] + b_pair[2] * Z.loc["NFE2L2"],
        "PDK2/PDK4_signature": BETA["intercept"] + BETA["PDK2"] * Z.loc["PDK2"] + BETA["PDK4"] * Z.loc["PDK4"],
    }
    for name, score in feats.items():
        a, p = auc_raw(score.values.astype(float), is_dn)
        rows.append(dict(context=ctx, n_dn=int(is_dn.sum()), n_ctrl=int((~is_dn).sum()), feature=name,
                         AUC_as_trained=round(a, 3), AUC_oriented=round(max(a, 1 - a), 3),
                         direction_reversed=(a < 0.5), p=round(p, 6),
                         Table2=TABLE2.get(ctx) if name == "PDK2/PDK4_signature" else np.nan))
res = pd.DataFrame(rows)
res.to_csv(os.path.join(OUTD, "head_to_head_auc.csv"), index=False)

# ---- Paired bootstrap: signature vs PTGS2 (strongest ref52 feature), B = 2000, as-trained convention ----
# Both scores are evaluated in the training direction without orientation
# (a reversed context keeps its as-trained AUC below 0.5), so the difference
# always reads "signature minus PTGS2" on the same scale. The direction-
# invariant values remain available in head_to_head_auc.csv (AUC_oriented).
rng = np.random.default_rng(42)
bt_rows = []
for ctx, coh, subgrp in CONTEXTS:
    if ctx == "GSE96804_train":
        continue
    if coh not in cache:
        continue
    Z, ph = restrict(*cache[coh], subgrp)
    is_dn = (ph["group"] != "Control").values.astype(bool)
    s1 = (BETA["intercept"] + BETA["PDK2"] * Z.loc["PDK2"] + BETA["PDK4"] * Z.loc["PDK4"]).values
    s2 = (orient["PTGS2"] * Z.loc["PTGS2"]).values
    def as_trained_auc(x):
        a, _ = auc_raw(x, is_dn); return a
    a1, a2 = as_trained_auc(s1), as_trained_auc(s2)
    idx = np.arange(len(s1)); diffs = []; n_skip = 0
    for _ in range(2000):
        b = rng.choice(idx, size=len(idx), replace=True)
        bd = is_dn[b]
        if bd.sum() < 2 or (~bd).sum() < 2:
            n_skip += 1
            continue
        ab = mannwhitneyu(s1[b][bd], s1[b][~bd]).statistic / (bd.sum() * (~bd).sum())
        cd = mannwhitneyu(s2[b][bd], s2[b][~bd]).statistic / (bd.sum() * (~bd).sum())
        diffs.append(ab - cd)
    lo, hi = np.percentile(diffs, [2.5, 97.5])
    p_two = 2 * min(np.mean(np.array(diffs) <= 0), np.mean(np.array(diffs) >= 0))
    bt_rows.append(dict(context=ctx, AUC_signature=round(a1, 3), AUC_PTGS2=round(a2, 3),
                        diff=round(a1 - a2, 3), boot_lo=round(lo, 3), boot_hi=round(hi, 3),
                        p_boot=round(min(p_two, 1.0), 4), B_valid=len(diffs), B_skipped=n_skip))
bt = pd.DataFrame(bt_rows)
bt.to_csv(os.path.join(OUTD, "signature_vs_PTGS2_bootstrap.csv"), index=False)

print("\n== Signature reproduction check (AUC_as_trained vs the Table 2 main values) ==")
chk = res[res.feature == "PDK2/PDK4_signature"][["context", "AUC_as_trained", "AUC_oriented", "Table2", "direction_reversed"]]
print(chk.to_string(index=False))
assert all(abs(r.AUC_as_trained - r.Table2) < 5e-4 for r in chk.itertuples() if not np.isnan(r.Table2)), "Table 2 reference mismatch"
print("\n== AUC matrix (AUC_oriented) ==")
print(res.pivot_table(index="feature", columns="context", values="AUC_oriented").round(3).to_string())
print("\n== Direction-reversal flags (contexts x features with as-trained AUC < 0.5) ==")
rev = res[res.direction_reversed][["context", "feature", "AUC_as_trained"]]
print(rev.to_string(index=False) if len(rev) else "(none)")
print("\n== Signature vs PTGS2 paired bootstrap (B = 2000 nominal; B_valid = resamples entering the interval) ==")
print(bt.to_string(index=False))
print("\nHEADTOHEAD_DONE")
