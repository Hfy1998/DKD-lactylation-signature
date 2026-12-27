# build_tableS9_packaged.py ----
# Presentation-layer builder for the packaged ESM_12 (Table S9) from the
# archived raw output of 18 (TableS9_single_vs_signature.csv in this folder):
# one override - the direction-reversed cohort's signature cell is shown as the
# Table 2 as-trained value (GSE30528: archive 0.906 -> packaged 0.094; the
# direction-invariant 0.906 is tabulated in Table S18) - plus one 14-field
# SUMMARY row documenting both conventions. Run from the project root;
# writes ../..(repository root)-relative nothing: pass the packaged target as
# argv[1] (defaults to the ESM_12 location used by the submission build).
import csv
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, 'TableS9_single_vs_signature.csv')
DST = sys.argv[1] if len(sys.argv) > 1 else 'ESM_12.csv'
NOTE = ('single-gene AUCs and DeLong comparisons use the cohort-oriented scoring convention '
        '(as-trained values in Table S18 (ESM_25) and in single_vs_signature_astrained.csv of the '
        'repository archive); signature AUCs follow the as-trained Table 2 convention (GSE30528 '
        'as-trained 0.094; the direction-invariant 0.906 is tabulated in Table S18)')
rows = list(csv.reader(open(SRC, encoding='utf-8-sig')))
hdr = rows[0]
i_sig = hdr.index('AUC_signature')
i_coh = hdr.index('cohort')
out = [hdr]
for r in rows[1:]:
    r = list(r)
    if r[i_coh] == 'GSE30528':
        assert r[i_sig] == '0.906', r
        r[i_sig] = '0.094'
    out.append(r)
out.append(['SUMMARY'] + [''] * (len(hdr) - 2) + [NOTE])
with open(DST, 'w', encoding='utf-8', newline='') as f:
    csv.writer(f).writerows(out)
print('wrote', DST, '| rows', len(out) - 1, '| fields/row:', sorted(set(len(r) for r in out)))
