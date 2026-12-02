#!/usr/bin/env python3
"""Summarize raw trials; standard library only. Timings are milliseconds."""
import argparse
import csv
import pathlib
import statistics as st
from collections import defaultdict

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('csv', nargs='+', type=pathlib.Path)
p.add_argument('--out', type=pathlib.Path, default=pathlib.Path('summary.csv'))
a = p.parse_args()
groups = defaultdict(list)
for path in a.csv:
    with path.open() as f:
        for row in csv.DictReader(f):
            key = tuple(row[k] for k in ('n','rank','depth','digits','security_check','q_primes','log2q_ceil','log2p_ceil','slots'))
            groups[key].append(row)
if not groups:
    raise SystemExit('No data rows found')
fields = ['n','rank','depth','digits','security_check','q_primes','log2q_ceil','log2p_ceil','slots','setups','trials']
ops = ['client_encrypt_ms','baseline_encrypt_ms','rankup_ms','client_encode_ms','baseline_encode_ms']
fields += [op+'_'+stat for op in ops for stat in ['median','q25','q75']]
fields += ['rankup_keygen_ms_median','client_speedup','client_plus_rankup_ms_median']
errors = ['client_error','baseline_error','rankup_error','rankup_delta']
fields += [e+'_max' for e in errors]
fields += ['client_precision_bits_worst','baseline_precision_bits_worst','rankup_precision_bits_worst']
sizes = ['client_payload_bytes','baseline_payload_bytes','rankup_payload_bytes','rankup_key_payload_bytes']
fields += sizes
summaries=[]
import math
for key,rows in sorted(groups.items(), key=lambda x:tuple(int(v) for v in x[0][:4])):
    seen=set()
    for r in rows:
        ident=(r['setup'],r['trial'])
        if ident in seen: raise SystemExit('Duplicate setup/trial in parameter group; summarize independent runs separately')
        seen.add(ident)
    d=dict(zip(fields[:9],key)); d['setups']=len({r['setup'] for r in rows}); d['trials']=len(rows)
    for op in ops:
        v=[float(r[op]) for r in rows]
        q=st.quantiles(v,n=4,method='inclusive') if len(v)>1 else v*3
        d.update({op+'_median':st.median(v),op+'_q25':q[0],op+'_q75':q[2]})
    kg={r['setup']:float(r['rankup_keygen_ms']) for r in rows}
    d['rankup_keygen_ms_median']=st.median(kg.values())
    d['client_speedup']=d['baseline_encrypt_ms_median']/d['client_encrypt_ms_median']
    d['client_plus_rankup_ms_median']=st.median(float(r['client_encrypt_ms'])+float(r['rankup_ms']) for r in rows)
    for e in errors: d[e+'_max']=max(float(r[e]) for r in rows)
    for name in ['client','baseline','rankup']:
        e=d[name+'_error_max']; d[name+'_precision_bits_worst']=-math.log2(e) if e else math.inf
    for s in sizes:
        values={r[s] for r in rows}
        if len(values)!=1: raise SystemExit('Inconsistent sizes in group')
        d[s]=values.pop()
    summaries.append(d)
a.out.parent.mkdir(parents=True,exist_ok=True)
with a.out.open('w') as f:
    w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(summaries)
print('n rank Qprimes | baseline Enc(ms) client Enc(ms) RankUp(ms) | client speedup | worst output error')
for d in summaries:
    print(f"{d['n']} {d['rank']} {d['q_primes']} | {d['baseline_encrypt_ms_median']:.3f} {d['client_encrypt_ms_median']:.3f} {d['rankup_ms_median']:.3f} | {d['client_speedup']:.2f} | {d['rankup_error_max']:.3e}")
# A compact table body for insertion in an existing LaTeX table.
with a.out.with_suffix('.tex').open('w') as f:
    f.write('% n & r & number of Q primes & baseline Encrypt ms & client Encrypt ms & server RankUp ms\\n'.replace('\\n','\n'))
    for d in summaries:
        f.write(f"{d['n']} & {d['rank']} & {d['q_primes']} & {d['baseline_encrypt_ms_median']:.3f} & {d['client_encrypt_ms_median']:.3f} & {d['rankup_ms_median']:.3f} " + r'\\'+'\n')
print('Wrote',a.out,'and',a.out.with_suffix('.tex'))
