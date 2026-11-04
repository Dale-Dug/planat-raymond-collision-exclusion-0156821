#!/usr/bin/env python3
"""Extract a compact geometric certificate from refinement diagnostics.
The extraction is not trusted: independent_bisection_coverage.py replays it.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse,hashlib,json
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--stages',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--prefix-chain',type=Path);a=p.parse_args()
ss=sorted(a.stages.glob('stage_[0-9][0-9][0-9]'));assert ss
steps=[]
for i,s in enumerate(ss):
 d=json.loads((s/'diagnostics.json').read_text());assert not d['negative_centers']
 steps.append({'leaves_before':d['leaves'],'geometry_before_sha256':d['input_geometry_sha256'],'splits':[[r['leaf'],r['split_axis_search_heuristic']] for r in d['inconclusive_boxes']],'leaves_after':d['next_leaves'],'geometry_after_sha256':hashlib.sha256((s/'next_geometry.json').read_bytes()).hexdigest()})
assert not steps[-1]['splits']
if a.prefix_chain:
 prefix=json.loads(a.prefix_chain.read_text());assert prefix['final_geometry_sha256']==steps[0]['geometry_before_sha256']
 ps=prefix['steps'];assert not ps[-1]['splits'];steps=ps[:-1]+steps
out={'kind':'Exact closed dyadic bisection chain','initial_geometry_sha256':steps[0]['geometry_before_sha256'],'final_geometry_sha256':steps[-1]['geometry_before_sha256'],'steps':steps,'scope':'Only coverage is certified by this chain; numerical positivity is a separate directed interval calculation.'}
a.output.write_text(json.dumps(out,separators=(',',':'))+'\n');print('Frozen',sum(len(s['splits']) for s in steps),'exact bisections in',len(steps),'stages')
