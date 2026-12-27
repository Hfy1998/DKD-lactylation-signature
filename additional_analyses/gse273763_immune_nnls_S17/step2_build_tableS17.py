# step2_build_tableS17.py ----
# Archive builder for the formal Table S17 (TableS17_gse273763_immune.csv,
# the packaged ESM_24): joins the frozen step outputs shipped in this folder -
# group_test <- gse273763_immune_tests_{log2CPM,medianRatio}.csv (feature =
# cell, BH_p = p.adj_BH18, scope = DN_vs_Ctrl); pdk_corr <-
# gse273763_pdk_corr_full.csv (feature = "gene x cell", keyed by
# caliber/gene/cell/scope); nnls_B_proxy <- gse273763_nnls_B_proxy.csv
# (B_fraction / PDK2_x_B all / PDK2_x_B DN_only per caliber). Machine-underflow
# p values (exactly 0 after the outputs' rounding) are shown as <2.2e-16.
# The 186 output rows equal the packaged ESM_24 row-for-row.
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROWS = ['block', 'caliber', 'feature', 'scope', 'median_DN', 'median_Ctrl', 'rho', 'p', 'BH_p', 'direction']


def fmt_p(v):
    try:
        f = float(v)
    except ValueError:
        return v
    return '<2.2e-16' if f == 0 else v


out = [ROWS]
for tag in ('log2CPM', 'medianRatio'):
    tb = list(csv.reader(open(os.path.join(HERE, 'gse273763_immune_tests_%s.csv' % tag), encoding='utf-8-sig')))
    for r in tb[1:]:
        d = dict(zip(tb[0], r))
        out.append(['group_test', tag, d['cell'], 'DN_vs_Ctrl', d['median_DN'], d['median_Ctrl'],
                    '', d['p'], d['p.adj_BH18'], d['direction']])
pc = list(csv.reader(open(os.path.join(HERE, 'gse273763_pdk_corr_full.csv'), encoding='utf-8-sig')))
for r in pc[1:]:
    d = dict(zip(pc[0], r))
    out.append(['pdk_corr', d['caliber'], '%s x %s' % (d['gene'], d['cell']), d['scope'],
                '', '', d['rho'], fmt_p(d['p']), '', ''])
nn = list(csv.reader(open(os.path.join(HERE, 'gse273763_nnls_B_proxy.csv'), encoding='utf-8-sig')))
for r in nn[1:]:
    d = dict(zip(nn[0], r))
    out.append(['nnls_B_proxy', d['caliber'], 'B_fraction', 'DN_vs_Ctrl',
                d['B_median_DN'], d['B_median_Ctrl'], '', fmt_p(d['B_p']), '', ''])
    out.append(['nnls_B_proxy', d['caliber'], 'PDK2_x_B', 'all',
                '', '', d['PDK2xB_rho'], fmt_p(d['PDK2xB_p']), '', ''])
    out.append(['nnls_B_proxy', d['caliber'], 'PDK2_x_B', 'DN_only',
                '', '', d['PDK2xB_DN_rho'], fmt_p(d['PDK2xB_DN_p']), '', ''])

dst = os.path.join(HERE, 'TableS17_gse273763_immune.csv')
with open(dst, 'w', encoding='utf-8', newline='') as f:
    csv.writer(f).writerows(out)
print('wrote', dst, '| rows', len(out) - 1)
print('TABLES17_BUILD_DONE')
