#!/usr/bin/env python3
"""Independent closed-cover proof: dense initial census plus exact bisection replay.
Avoids an exponentially large dense grid at the final depth. Every bisection
replaces one closed dyadic interval by its two closed halves in exactly one
coordinate, leaving the other three intervals unchanged.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse,hashlib,json,subprocess,sys
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--initial-geometry',type=Path,required=True);p.add_argument('--chain',type=Path,required=True);p.add_argument('--final-geometry',type=Path,required=True);p.add_argument('--receipt',type=Path,required=True);a=p.parse_args();R=Path(__file__).resolve().parent
initial_receipt=a.receipt.with_name(a.receipt.stem+'_initial_dense.json')
subprocess.run([sys.executable,str(R/'independent_dense_coverage.py'),'--geometry',str(a.initial_geometry),'--receipt',str(initial_receipt)],check=True)
dense=json.loads(initial_receipt.read_text());assert dense['status']=='PASS_INDEPENDENT_DENSE_CLOSED_COVER' and dense['all_cells_covered_exactly_once']
current=json.loads(a.initial_geometry.read_text());current=current.get('leaves',current) if isinstance(current,dict) else current
c=json.loads(a.chain.read_text());initial_hash=hashlib.sha256(a.initial_geometry.read_bytes()).hexdigest();assert dense['geometry_sha256']==initial_hash==c['initial_geometry_sha256']
current_hash=initial_hash;total=0
for number,s in enumerate(c['steps']):
 assert s['leaves_before']==len(current) and s['geometry_before_sha256']==current_hash
 replacements={}
 for index,axis in s['splits']:
  assert isinstance(index,int) and 0<=index<len(current) and index not in replacements
  assert isinstance(axis,int) and 0<=axis<4
  box=current[index];assert len(box)==4
  for d,m in box:assert isinstance(d,int) and isinstance(m,int) and d>=0 and 0<=m<1<<d
  left=[v.copy() for v in box];right=[v.copy() for v in box];d,m=box[axis]
  left[axis]=[d+1,2*m];right[axis]=[d+1,2*m+1]
  replacements[index]=(left,right)
 new=[]
 for index,box in enumerate(current):
  if index in replacements:new.extend(replacements[index])
  else:new.append(box)
 assert len(new)==s['leaves_after']==len(current)+len(replacements)
 current=new;total+=len(replacements)
 current_hash=hashlib.sha256((json.dumps(current,separators=(',',':'))+'\n').encode()).hexdigest();assert current_hash==s['geometry_after_sha256'],number
final=json.loads(a.final_geometry.read_text());final=final.get('leaves',final) if isinstance(final,dict) else final
assert current==final
final_hash=hashlib.sha256(a.final_geometry.read_bytes()).hexdigest();assert final_hash==c['final_geometry_sha256']==current_hash
res={'status':'PASS_INDEPENDENT_INITIAL_DENSE_AND_EXACT_BISECTION_CLOSED_COVER','initial_boxes':dense['boxes'],'initial_dense_elementary_cells':dense['elementary_cells_checked'],'exact_bisections_replayed':total,'final_boxes':len(final),'final_max_dyadic_depth':max(d for box in final for d,m in box),'initial_geometry_sha256':initial_hash,'final_geometry_sha256':final_hash,'chain_sha256':hashlib.sha256(a.chain.read_bytes()).hexdigest(),'all_final_boxes_closed_and_cover_entire_four_torus':True,'proof':'The initial dense census covers every closed elementary cell exactly once in its interior. Each recorded exact dyadic bisection preserves the closed union and disjoint interiors. The replayed final list agrees exactly with the independently supplied final geometry.','scope':'Exact closed coverage only; positivity is certified separately.'}
a.receipt.write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
