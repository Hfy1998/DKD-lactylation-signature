"""s34b_gc_dedup_enrich.py - Glucocorticoid-cluster audit of the iLINCS reversal table.

The shipped TableB3/Table S23 (top 50) contains multiple rows per
glucocorticoid perturbation under different name strings (IUPAC names,
supplier catalog IDs, prodrug esters) without deduplication, and the count
"17 of the 50 strongest" was read as an enrichment statement. This script
re-annotates the full top-120 reversing-signature set (primary full-DEG
query) with iLINCS metadata, classifies glucocorticoid perturbations by
lincspertid / normalized compound identity, deduplicates to unique
compounds, and computes a Fisher exact test of the HCC515 concentration of
glucocorticoid signatures within the top-120 (exploratory, within-top-120
test; the whole-library background of 9,565 negative signatures was not
retained offline, so no whole-library enrichment is claimed).
No API calls; offline from downloads/.
Output: TableB3b_gc_cluster_audit.csv + stdout summary.
"""
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict

BASE = os.path.dirname(os.path.abspath(__file__))
DL = os.path.join(BASE, 'downloads')

metas = json.load(open(os.path.join(DL, 'signaturemeta_all.json'), encoding='utf-8'))
rnB = json.load(open(os.path.join(DL, 'concordances_LIB_5_final_fullDEG_rankedNeg.json'), encoding='utf-8'))

# corticosteroid name moieties (common/USP/IUPAC fragments); a row is GC if its
# compound string matches one of these OR its lincspertid meta names do
GC_MOIETIES = [
    'glucocorticoid', 'cortico', 'dexamethas', 'betamethas', 'flumethas',
    'fluticasone', 'mometasone', 'rimexolone', 'medrysone', 'budesonide',
    'flunisolide', 'triamcinol', 'prednisol', 'predniso', 'hydrocortisone',
    'cortisol', 'cortisone', 'desonide', 'fluocinolone', 'halcinonide',
    'loteprednol', 'beclomethasone', 'clobetasol', 'desoximetasone',
    '9-fluoro-11,17,21-trihydroxy', '11,17,21-trihydroxy', '17-hydroxy-21',
    'fluoromethyl', 'androstadiene', 'pregna-', '21-chloro-17-hydroxy',
    '11beta,17', '(8xi,11beta', '9-fluoro-11', 'spectrum_000898',
    'ac1o8pyd', 'hms2093j15',
]
gc_re = re.compile('|'.join(re.escape(x) for x in GC_MOIETIES), re.I)


def meta_of(sid):
    return metas.get(sid) or {}


def parse_lincs_sid(lsid):
    m = re.match(r'^([^_]+)_(.+?)_(\d+[HM])_?:?.*$', lsid or '')
    return m.group(2) if m else ''


rows = []
for r in rnB:
    sid = r['signatureID']
    m = meta_of(sid)
    lsid = r.get('lincsSigID') or ''
    cell = str(m.get('cellline') or parse_lincs_sid(lsid) or '')
    compound = str(m.get('compound') or '')
    pert_id = str(m.get('lincspertid') or '')
    moas = str(m.get('integratedMoAs') or '')
    dose = str(m.get('concentration') or '')
    tp = str(m.get('time') or '')
    gc_flag = bool(gc_re.search(compound) or gc_re.search(moas) or gc_re.search(pert_id))
    # additional IUPAC-pattern check on the compound string
    if not gc_flag and compound and re.search(r'pregna|androst|fluoro.*hydroxy|21-(chloro|hydroxy)', compound, re.I):
        gc_flag = True
    rows.append(dict(signatureID=sid, lincsSigID=lsid, cellline=cell, compound=compound,
                     lincspertid=pert_id, MoA=moas, dose=dose, timepoint=tp,
                     similarity=r.get('similarity'), is_gc=gc_flag))

n120 = len(rows)
gc_rows = [r for r in rows if r['is_gc']]
print('top-120 rows: %d | GC-classified: %d' % (n120, len(gc_rows)))
print('cellline counts (top-120):', dict(Counter(r['cellline'] for r in rows)))
print('GC cellline counts:', dict(Counter(r['cellline'] for r in gc_rows)))

# unique perturbation compounds among GC rows (by lincspertid, else compound string)
uniq_gc = {}
for r in gc_rows:
    key = r['lincspertid'] or r['compound']
    uniq_gc.setdefault(key, set()).add(r['compound'])
print('unique GC perturbation IDs: %d' % len(uniq_gc))
for k, names in sorted(uniq_gc.items()):
    print('   %s -> %s' % (k, ' | '.join(sorted(names))))

# Fisher exact: GC vs non-GC x HCC515 vs non-HCC515, within the top-120
a = sum(1 for r in gc_rows if r['cellline'] == 'HCC515')
b = sum(1 for r in gc_rows if r['cellline'] != 'HCC515')
c_ = sum(1 for r in rows if not r['is_gc'] and r['cellline'] == 'HCC515')
d = sum(1 for r in rows if not r['is_gc'] and r['cellline'] != 'HCC515')
print('2x2 GC x HCC515 within top-120: a=%d b=%d c=%d d=%d' % (a, b, c_, d))
try:
    from scipy.stats import fisher_exact
    OR, p = fisher_exact([[a, b], [c_, d]], alternative='two-sided')
    print('Fisher exact: OR=%.3f P=%.4g' % (OR, p))
except Exception as e:
    print('scipy unavailable:', e)

# position of GC rows within the ranked list (rank = index in rnB, 1-based)
gc_ranks = sorted(rows.index(r) + 1 for r in gc_rows)
print('GC ranks within 120:', gc_ranks)

out = os.path.join(BASE, 'TableB3b_gc_cluster_audit.csv')
with open(out, 'w', newline='', encoding='utf-8-sig') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    for r in rows:
        w.writerow({**r, 'is_gc': 'yes' if r['is_gc'] else 'no'})
print('wrote', out)
print('S34B_DONE')