# build_tableS9_packaged.py ----
# Presentation-layer builder for the packaged ESM_12 (Table S9) from two
# archived sources: 18's output (TableS9_single_vs_signature.csv, for the
# observed medians and direction columns) and 18b's as-trained output
# (single_vs_signature_astrained.csv, for the AUC and DeLong columns).
# All AUC and DeLong columns follow the as-trained convention of Table 2.
# Run from the project root; writes to argv[1] (the packaged target).
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC18 = os.path.join(HERE, 'TableS9_single_vs_signature.csv')
SRC18B = os.path.join(HERE, 'single_vs_signature_astrained.csv')
DST = sys.argv[1] if len(sys.argv) > 1 else 'ESM_12.csv'

def load(p):
    rr = list(csv.reader(open(p, encoding='utf-8-sig')))
    return {r[0]: dict(zip(rr[0], r)) for r in rr[1:] if r}


ar = load(SRC18)
ast = load(SRC18B)

hdr = ['cohort', 'n_case', 'n_ctrl', 'AUC_signature', 'AUC_PDK4', 'PDK4_dir',
       'AUC_PDK2', 'PDK2_dir', 'DeLong_sig_vs_PDK4', 'DeLong_sig_vs_PDK2',
       'PDK4_median_case', 'PDK4_median_ctrl', 'PDK2_median_case', 'PDK2_median_ctrl']
out = [hdr]
for coh, a in ar.items():
    b = ast.get(coh)
    if b is None:
        continue
    out.append([a.get('cohort', coh), a.get('n_case', ''), a.get('n_ctrl', ''),
                b.get('AUC_signature', ''), b.get('AUC_PDK4_as_trained', ''), a.get('PDK4_dir', ''),
                b.get('AUC_PDK2_as_trained', ''), a.get('PDK2_dir', ''),
                b.get('DeLong_sig_vs_PDK4_ast', ''), b.get('DeLong_sig_vs_PDK2_ast', ''),
                a.get('PDK4_median_case', ''), a.get('PDK4_median_ctrl', ''),
                a.get('PDK2_median_case', ''), a.get('PDK2_median_ctrl', '')])
NOTE = ('All AUC and DeLong columns follow the as-trained convention of Table 2 '
        '(the direction-invariant GSE30528 value is in Table S18); the median and '
        'direction columns are observed descriptive values. Per-context '
        'observed-direction values are given in Table S18.')
out.append(['SUMMARY'] + [''] * (len(hdr) - 2) + [NOTE])
with open(DST, 'w', encoding='utf-8', newline='') as f:
    csv.writer(f).writerows(out)
print('wrote', DST, '| rows', len(out) - 1, '| widths:', sorted(set(len(r) for r in out)))
print('BUILD_TABLES9_DONE')