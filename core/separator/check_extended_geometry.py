#!/usr/bin/env python3
"""Independently verify exported finite closed-rectangle coverage using rationals."""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import argparse,csv,hashlib,json
from flint import arb,ctx
ROOT=Path(__file__).resolve().parent;ctx.prec=256
ap=argparse.ArgumentParser();ap.add_argument('result',nargs='?',default='result_0_1_to_1_5.json');args=ap.parse_args()
summary=json.loads((ROOT/args.result).read_text());edges=list(map(F,summary['exact_time_edges']))
assert edges[0]==F(summary['t_range'][0]) and edges[-1]==F(summary['t_range'][1])
assert all(a<b for a,b in zip(edges,edges[1:]))
floor=F(summary['exact_admission_threshold']);floorball=arb(floor.numerator)/floor.denominator
p=ROOT/summary['leaf_csv'];assert hashlib.sha256(p.read_bytes()).hexdigest()==summary['leaf_sha256']
bins=defaultdict(list);worst=None;extra_count=0
for row in csv.DictReader(p.open()):
 i=int(row['time_index']);j=int(row['height_index']);assert 0<=i<len(edges)-1 and 0<=j<50
 a,b,c,d=(F(row[k]) for k in ['t0','t1','y0','y1'])
 assert edges[i]<=a<b<=edges[i+1] and F(j,50)<=c<d<=F(j+1,50)
 lower=arb(row['lower_bound_ball']);assert lower>floorball and row['proved']=='True'
 bins[i,j].append((a,b,c,d));extra_count+=a>=F(3,16)
 if worst is None or lower<worst:worst=lower
assert set(bins)=={(i,j) for i in range(len(edges)-1) for j in range(50)}
area=F(0)
for (i,j),rects in bins.items():
 A=sum(((b-a)*(d-c) for a,b,c,d in rects),F(0));assert A==(edges[i+1]-edges[i])/50;area+=A
 for k,R in enumerate(rects):
  for S in rects[k+1:]:
   assert not (max(R[0],S[0])<min(R[1],S[1]) and max(R[2],S[2])<min(R[3],S[3]))
assert area==edges[-1]-edges[0]
out={'result':'PASS','closed_seeds':len(bins),'closed_leaves':sum(map(len,bins.values())),
     'full_t_range':summary['t_range'],'full_y_range':['0','1'],'exact_area':str(area),
     'leaves_starting_at_or_above_3_16':extra_count,'minimum_reloaded_lower_bound':worst.str(100,more=True),
     'all_faces_seams_and_corners_covered':True,'csv_sha256':summary['leaf_sha256']}
(ROOT/('geometry_'+Path(args.result).stem+'.json')).write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
