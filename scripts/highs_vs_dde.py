#!/usr/bin/env python3
"""Compare DDE with HiGHS on the sensor instances.

  python3 highs_vs_dde.py [highs_dir] [dde]   (defaults: highs dde_sensor_results.csv)

Reads highs_dir/highs_*.csv and the DDE results, either the combined file
dde_sensor_results.csv or a folder of n*_ov.csv files; writes highs_vs_dde.csv
and prints a table per (n, family, budget) and per (n, family).
"""
import csv, glob, re, sys, statistics as st
from collections import defaultdict

HD = sys.argv[1] if len(sys.argv) > 1 else 'highs'
DD = sys.argv[2] if len(sys.argv) > 2 else 'dde_sensor_results.csv'
NAME = re.compile(r'SN-[UC]-n(\d+)-\d+_([SOI])_b(\d+)')

H = {}
for f in glob.glob(f'{HD}/highs_*.csv'):
    for r in csv.DictReader(open(f)):
        H[r['instance']] = r
D = {}
if DD.endswith('.csv'):                      # combined file: one row per instance
    for r in csv.DictReader(open(DD)):
        D[NAME.search(r['instance']).group(0)] = {'Best': r['best'], 'Average': r['average']}
else:                                        # folder of per-size files
    for f in glob.glob(f'{DD}/n*_ov.csv'):
        for r in csv.DictReader(open(f)):
            D[NAME.search(r['InstanceLabel']).group(0)] = r
missing = sorted(set(H) - set(D))
if missing:
    print(f'WARNING: {len(missing)} HiGHS instances have no DDE result, e.g. {missing[:3]}')

rows = []
for k in sorted(set(H) & set(D)):
    h, d = H[k], D[k]
    n, fam, b = NAME.search(k).groups()
    opt = h['optimal'] == 'True'
    hobj = float(h['objective']) if h['objective'] not in ('', 'None') else None
    ub = float(h['bound'])
    best, avg = float(d['Best']), float(d['Average'])
    T = max(2.0, 15.0 * int(n) / 1000.0)
    rows.append(dict(
        instance=k, n=int(n), family=fam, budget=int(b), highs_optimal=opt,
        highs_obj=hobj, highs_bound=ub, highs_time=float(h['time_s']),
        dde_best=best, dde_avg=avg, dde_T=T,
        # gap to optimum if proven, else to the HiGHS upper bound (upper limit on true gap)
        best_gap_pct=100 * (ub - best) / ub, avg_gap_pct=100 * (ub - avg) / ub,
        best_vs_highs_pct=None if hobj is None else 100 * (best - hobj) / hobj,
        avg_vs_highs_pct=None if hobj is None else 100 * (avg - hobj) / hobj,
        dde_hits_opt=opt and best >= hobj, dde_above_bound=best > ub + 1e-6))

if not rows:
    sys.exit('no instances in common - check the folders')
with open('highs_vs_dde.csv', 'w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

bad = [r['instance'] for r in rows if r['dde_above_bound']]
print(f'instances compared: {len(rows)}   DDE above HiGHS bound (should be 0): {len(bad)}', bad[:5])
print('\nProven optimal:', sum(r['highs_optimal'] for r in rows),
      '| DDE best = optimum on', sum(r['dde_hits_opt'] for r in rows),
      '| DDE average = optimum on', sum(r['highs_optimal'] and r['dde_avg'] >= r['highs_obj'] for r in rows))


def table(keyf, title):
    g = defaultdict(list)
    for r in rows:
        g[keyf(r)].append(r)
    print(f'\n{title}')
    print(f"{'class':>12} {'#':>3} | {'opt':>3} {'DDEhit':>6} | {'open':>4} {'DDE>H':>5} {'DDE=H':>5} "
          f"{'DDE<H':>5} {'+%vsH':>7} {'gapUB%':>7} | {'tH(s)':>6} {'T(s)':>5}")
    for c in sorted(g):
        L = g[c]; O = [r for r in L if r['highs_optimal']]; P = [r for r in L if not r['highs_optimal']]
        imp = [r['best_vs_highs_pct'] for r in P if r['best_vs_highs_pct'] is not None]
        print(f"{' '.join(map(str, c)):>12} {len(L):>3} | {len(O):>3} {sum(r['dde_hits_opt'] for r in O):>6} | "
              f"{len(P):>4} {sum(r['dde_best'] > r['highs_obj'] for r in P):>5} "
              f"{sum(r['dde_best'] == r['highs_obj'] for r in P):>5} {sum(r['dde_best'] < r['highs_obj'] for r in P):>5} "
              f"{(st.mean(imp) if imp else 0):7.2f} {(st.mean(r['best_gap_pct'] for r in P) if P else 0):7.2f} | "
              f"{st.mean(r['highs_time'] for r in L):6.1f} {L[0]['dde_T']:5.1f}")


table(lambda r: (r['n'], r['family'], r['budget']), 'By n, family, budget')
table(lambda r: (r['n'], r['family']), 'By n, family')
print('\nopt = HiGHS proved optimal; DDEhit = DDE best equals it.  open = time limit;'
      '\nDDE>H/=/< = DDE best vs HiGHS incumbent; +%vsH = mean improvement over HiGHS;'
      '\ngapUB% = mean (bound - DDE best)/bound, an upper limit on DDE\'s true gap.')
