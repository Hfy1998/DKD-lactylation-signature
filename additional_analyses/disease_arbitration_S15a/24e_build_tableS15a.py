# 24e_build_tableS15a.py ----
# Archive builder for Table S15a (TableS15a_disease_arbitration.csv, the
# packaged ESM_20): merges (i) the 24 arbitration/proxy/asymmetry rows from
# results/aux/disease_arbitration.csv, (ii) the 19g fixed training-z medians
# (control_sensitivity_S10/train_z_gpl24120_medians.csv), (iii) the 24d FFPE
# proxy rows under both matrix-M calibers (gse273763_proxy_corr.csv), and
# (iv) the GSE294519 tubular-proxy row recomputed here from the raw DSP matrix
# (data/GSE294519/GSE294519_Normalization_data_allsamples.txt.gz; frozen
# coefficients, within-cohort z, signature score vs the mean of the raw
# LRP2/CUBN values (see the DSP row note below).
# Notes carry the shipped presentation wording, so the archive matches the
# packaged ESM_20 row-for-row. Run from the project root.
import csv
import gzip
import io
import os
import sys

import numpy as np
from scipy.stats import spearmanr

HERE = os.path.dirname(os.path.abspath(__file__))
CTL = os.path.join(HERE, '..', 'control_sensitivity_S10')
OUT = 'results/aux/disease_arbitration.csv'
DEST = os.path.join(HERE, 'TableS15a_disease_arbitration.csv')

BETA = {}
with open('results/frozen/final_model_coefficients.csv', encoding='utf-8-sig') as f:
    for r in csv.DictReader(f):
        BETA[r['term']] = float(r['canonical_deviance'])

zrow = lambda v: (np.asarray(v, float) - np.mean(v)) / np.std(v, ddof=1)

# ---- GSE294519 tubular-proxy row (recomputed) ----
with gzip.open(os.path.join('data', 'GSE294519', 'GSE294519_Normalization_data_allsamples.txt.gz'),
               'rt', encoding='utf-8', errors='replace') as f:
    import pandas as pd
    D = pd.read_csv(f, sep='\t', header=0, index_col=0)
D.columns = [str(c).replace(' ', '') for c in D.columns]
rn = [s.upper().strip() for s in D.index]
if len(set(rn)) != len(rn):
    mu = D.mean(axis=1)
    keep = {}
    for i, s in enumerate(rn):
        if s not in keep or mu.iloc[i] > mu.iloc[keep[s]]:
            keep[s] = i
    D = D.iloc[sorted(keep.values())]
    rn = [s.upper().strip() for s in D.index]
D.index = rn
D = D.apply(lambda c: c.astype('float64'))
y294 = np.array([1 if c.startswith('DKD') else 0 for c in D.columns])
score = (BETA['(Intercept)'] + BETA['PDK2'] * zrow(D.loc['PDK2'].values)
         + BETA['PDK4'] * zrow(D.loc['PDK4'].values))
# tubular proxy = mean of the RAW LRP2/CUBN values (the original audit
# computation; Spearman is not invariant to the averaging scale, so the
# z-scored mean used by mk_proxies would give a slightly different row)
tub = D.loc[['LRP2', 'CUBN']].mean(axis=0).values
rho294, p294 = spearmanr(score, tub)
dsp_row = ['score_vs_tub_GSE294519', round(float(rho294), 3), '', '', int(len(y294)), '',
           '%.3f' % round(float(p294), 3),
           'tubular-region DSP cohort; tubular proxy = mean of raw LRP2/CUBN']

# ---- merge ----
ar = list(csv.reader(open(OUT, encoding='utf-8-sig')))
rows = {r[0]: r for r in ar[1:] if r}
order_24 = ['HT_vs_LD_GPL24120', 'HT_vs_LD_GPL24120_PDK4',
            'score_vs_tub_GSE96804', 'score_vs_fib_GSE96804',
            'score_vs_tub_GSE96804_DNonly', 'score_vs_fib_GSE96804_DNonly',
            'score_vs_tub_GSE142025', 'score_vs_fib_GSE142025',
            'PDK2mac_minus_PDK4mac_GSE142025', 'PDK2mac_vs_PDK4mac_Steiger_GSE142025',
            'PDK2mac_controlsub_GSE142025', 'PDK2mac_partial_GSE142025',
            'PDK2mac_minus_PDK4mac_GSE142025_DKDonly']
CI = '; complete separation, CI as in Table 2 (percentile bootstrap, B = 4,000, seed 42)'

out = [['analysis', 'estimate', 'lo', 'hi', 'n1', 'n2', 'p', 'note']]
out.append(rows['HT_vs_LD_GPL24120'][:7] + [rows['HT_vs_LD_GPL24120'][7] + CI])
meds = list(csv.reader(open(os.path.join(CTL, 'train_z_gpl24120_medians.csv'), encoding='utf-8-sig')))
for r in meds[1:]:
    d = dict(zip(meds[0], r))
    out.append(['median_score_%s_GPL24120' % d['group'], d['median_score_training_z'],
                '', '', d['n'], '', '', 'descriptive summary (no test); single fixed training-set z anchor'])
out.append(rows['HT_vs_LD_GPL24120_PDK4'][:7] + [rows['HT_vs_LD_GPL24120_PDK4'][7] + CI])
for k in order_24[2:]:
    out.append(rows[k])
px = [r for r in csv.reader(open('results/aux/gse273763_proxy_corr.csv', encoding='utf-8-sig'))][1:]
for r in px:
    out.append([r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7]])
out.append(dsp_row)

with open(DEST, 'w', encoding='utf-8', newline='') as f:
    csv.writer(f).writerows(out)
print('wrote', DEST, '| rows', len(out) - 1, '| DSP row:', dsp_row)
print('TABLES15A_BUILD_DONE')
