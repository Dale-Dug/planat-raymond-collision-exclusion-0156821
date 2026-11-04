#!/usr/bin/env python3
"""Independent replay of the exact spatial bank and closed cover.

Rebuilds rough-label/bin geometry and the complete inverse-product support
from integers, recomputes every interval lower bound using an independently
grouped c(x) formula, verifies all branches and all natural-index seams.
The source bank itself is freshly rebuilt by certify_spatial_general.py.
"""
import sys
if not __debug__ or sys.flags.optimize:
 raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import argparse,hashlib,json,math
from flint import arb,ctx
ctx.prec=192
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--heat',default='156821/1000000');ap.add_argument('--delta',default='73/1000')
ap.add_argument('--mix',default='13/14');ap.add_argument('--floor',default='1/790')
ap.add_argument('--output',required=True,type=Path)
ap.add_argument('--anchor-index',type=int,default=0)
ap.add_argument('--start-index',type=int,required=True)
ap.add_argument('--stop-index',type=int,required=True)
ap.add_argument('--tail-index',type=int,default=2400000)
ap.add_argument('--wall',type=int,default=72382294738709)
ap.add_argument('--recovery',choices=['ordinary','constrained'],default='ordinary')
args=ap.parse_args();OUT=args.output.resolve()
heat,deltaq,mixq,floorq=map(F,(args.heat,args.delta,args.mix,args.floor))
assert 0<heat<=F(1,5) and 0<deltaq<1 and 0<mixq<=1 and floorq>0
X,C,H,W=6000000185827,690988,args.tail_index,args.wall
assert args.anchor_index==0 or C<args.anchor_index<H
assert C<=args.start_index<args.stop_index<=H
assert not args.anchor_index or args.start_index>=args.anchor_index

def q(v):
 v=F(v);return arb(v.numerator)/v.denominator

def enc(v):return v.str(90,more=True)

def c(x):
 x=arb(x);D=1+x*x
 return D.log()/8-(4*arb.pi()).log()/4-1/(2*D)

bp=OUT/'source_bank.json';rp=OUT/'simple_spatial.json'
bank=json.loads(bp.read_text());result=json.loads(rp.read_text())
for data in (bank,result):
 assert data['heat']==str(heat) and data['upper_heat']=='1/5'
 assert data['delta']==str(deltaq) and data['mix']==str(mixq)
 assert (data['X'],data['C'],data['H'],data['W'])==(X,C,H,W)
 assert data['anchor_index']==args.anchor_index
 assert data['start_index']==args.start_index and data['stop_index']==args.stop_index
 assert data['source_x_formula']==(str(X) if args.anchor_index==0 else f'4*pi*({args.anchor_index}^2-1/80)')
assert result['floor']==str(floorq)
assert result['source_bank_sha256']==hashlib.sha256(bp.read_bytes()).hexdigest()
assert result['all_pass'] and not result['failures']

# Independent integer support/bin reconstruction; no coefficient arrays reused.
smooth=[];rough=[];expected_bins={}
for n in range(1,C+1):
 r=n
 for p in (2,3,5,7):
  while r%p==0:r//=p
 if r==1:smooth.append(n)
 if n>1 and math.gcd(n,210)==1:
  rough.append(n);e=n.bit_length()-1;i=16*e+(16*n//(1<<e))-16
  if i not in expected_bins:expected_bins[i]=[n,0,0]
  expected_bins[i][0]=min(expected_bins[i][0],n)
  expected_bins[i][1]+=1;expected_bins[i][2]+=n
assert len(smooth)==bank['smooth_source_count']==1160
assert len(rough)==bank['nonunit_rough_fibres']==157939
inverse_indices=[n for n in smooth if n<=128]
assert len(inverse_indices)==bank['inverse_count']==53
product_support={n*d for n in smooth for d in inverse_indices}
assert len(product_support)==bank['full_inverse_product_support']==3323
assert bank['inverse_defect_constant']==0
inv_rows=bank['inverse_abs_upper'];defect_rows=bank['defect_abs_upper']
assert [int(d) for d,v in inv_rows]==inverse_indices
assert len({int(m) for m,v in defect_rows})==len(defect_rows)
assert {int(m) for m,v in defect_rows}==product_support-{1}
# On import take another outward upper endpoint, preserving the lower-bound direction.
inv=[(int(d),arb(v).upper()) for d,v in inv_rows]
defect=[(int(m),arb(v).upper()) for m,v in defect_rows]
assert all(v>=0 for _,v in inv+defect)
assert inv[0]==(1,arb(1))
assert sum((v for _,v in defect),arb(0))<1
assert len(expected_bins)==len(bank['bins'])==224
bins=[]
for i,r,v,count,total in bank['bins']:
 assert [r,count,total]==expected_bins[i]
 z=arb(v);assert z>0;bins.append((r,z))
P1,M1=arb(bank['P1']),arb(bank['M1']);assert P1>0 and M1>0
mix,delta,a,b=q(mixq),q(deltaq),q(heat),q(F(1,5))
vstar=delta*(mix/P1**2+(1-mix)/M1**2).sqrt()
rough_total=sum((v for _,v in bins),arb(0))
assert rough_total.overlaps(arb(bank['rough_total'])) and vstar.overlaps(arb(bank['vstar']))
V=rough_total+vstar;h=delta*(V/vstar).sqrt()
assert V.overlaps(arb(bank['V'])) and h.overlaps(arb(bank['h']))
assert h>0 and V>vstar>0
inv=[(arb(d).log(),v) for d,v in inv]
defect=[(arb(m).log(),v) for m,v in defect]
bins=[(arb(r).log(),v) for r,v in bins]
anchor_x=arb(X) if args.anchor_index==0 else 4*arb.pi()*(args.anchor_index**2-b/16)
cX=c(anchor_x)
assert anchor_x.overlaps(arb(bank['source_x'])) and cX.overlaps(arb(bank['source_c']))

original_edges=[690988,791551,892114,992677,1093240,1193803,1294366,1394929,1495493,1596056,1696619,1797182,1897746,2098872,2299999]
edges=[args.start_index]+[x for x in original_edges if args.start_index<x<args.stop_index]+[args.stop_index]
seed_count=len(edges)-1
assert result['initial_edges']==edges
rows=result['leaves'];assert len(rows)==result['leaf_count']>=seed_count
assert result['split_count']==len(rows)-seed_count
assert rows[0]['L']==args.start_index and rows[-1]['U']==args.stop_index
assert all(r['L']<r['U'] for r in rows)
assert all(r['U']==z['L'] for r,z in zip(rows,rows[1:]))
assert sum(r['U']-r['L'] for r in rows)==args.stop_index-args.start_index
byseed=defaultdict(list);fresh=[];critical_numerators=[];active=[];needed=0
for row in rows:
 lo,hi,i=row['L'],row['U'],row['seed'];assert 0<=i<seed_count
 assert edges[i]<=lo<hi<=edges[i+1]
 byseed[i].append((lo,hi))
 xL=arb(X) if lo==C else 4*arb.pi()*(lo*lo-b/16)
 cc=c(xL);s=arb(0) if (lo==C and args.anchor_index==0) or lo==args.anchor_index else a*(cc-cX);assert s>=0
 E=sum((v*(-s*lg).exp() for lg,v in inv),arb(0))
 D0=sum((v*(-s*lg).exp() for lg,v in defect),arb(0))
 assert E>0 and D0<1
 Lcore=(1-D0)/E;assert Lcore>0
 qbin=sum((v*(-2*s*lg).exp() for lg,v in bins),arb(0))/V
 assert 0<=qbin<1
 old=h*(1-qbin).sqrt();threshold=h/(1-qbin).sqrt()
 use=args.recovery=='constrained' and bool(Lcore>threshold);assert use==row['uses_constrained_core_branch']
 if use:
  assert Lcore*Lcore-h*h>0
  recovery=Lcore-qbin.sqrt()*(Lcore*Lcore-h*h).sqrt()
 else:recovery=old
 sig=arb(1)/2+a*cc;B0=sig-1;root=a.sqrt()
 factor=arb.pi().sqrt()/root*(-B0*B0/a).exp()
 debit=factor*(((a*arb(hi).log()/2-B0)/root).erfi()-((a*arb(C).log()/2-B0)/root).erfi())
 margin=recovery-debit
 assert margin>q(floorq)
 assert -arb(1)/2+a*(arb(hi).log()/2-cc)<0
 assert 4*cc>arb(hi).log()
 assert arb(row['margin'])>q(floorq)
 # No equality of recomputed radii is assumed; each fresh lower enclosure passes.
 lower=int((margin.lower()*10**15).floor().fmpz())-1
 critical_numerators.append(lower);active.append(use)
 if not (old-debit>q(floorq)):needed+=1
 fresh.append({'L':lo,'U':hi,'margin':enc(margin),'core_branch':use,'old_margin':enc(old-debit)})
assert set(byseed)==set(range(seed_count))
for i,ints in byseed.items():
 ints.sort();assert ints[0][0]==edges[i] and ints[-1][1]==edges[i+1]
 assert all(r[1]==z[0] for r,z in zip(ints,ints[1:]))
 assert sum(hi-lo for lo,hi in ints)==edges[i+1]-edges[i]
assert sum(active)==result['constrained_core_leaf_count']
assert all(not x or y for x,y in zip(active,active[1:]))
num=min(critical_numerators);floor_cert=F(num,10**15);assert floor_cert>floorq
critical=critical_numerators.index(num);whole,rem=divmod(num,10**15)
common_decimal=f'{whole}.{rem:015d}'

def wall(n,t):return 4*arb.pi()*(arb(n)**2-q(t)/16)
walls={'X_minus_C_wall_at_a':arb(X)-wall(C,heat),
 'C_plus_1_wall_at_b_minus_X':wall(C+1,F(1,5))-X,
 'W_minus_H_wall_at_a':arb(W)-wall(H,heat),
 'H_plus_1_wall_at_b_minus_W':wall(H+1,F(1,5))-W}
assert all(v>0 for v in walls.values())
eta=F(1,2)-F(1,5)/F(2*X**2)-F(1,25)*F(22,7)/F(16*X)
assert eta>F(49,100)
out={'status':'PASS_INDEPENDENT_STRONGER_SPATIAL_CLOSED_COVER','heat':str(heat),'upper_heat':'1/5',
 'anchor_index':args.anchor_index,'start_index':args.start_index,'stop_index':args.stop_index,'source_x_formula':bank['source_x_formula'],'recovery_method':args.recovery,'delta':str(deltaq),'mix':str(mixq),'admission_floor':str(floorq),'X':X,'C':C,'H':H,'W':W,
 'source_smooth_count':1160,'inverse_count':53,'full_inverse_product_support':3323,'rough_fibres':157939,'bins':224,
 'closed_leaves':len(rows),'constrained_core_leaves':sum(active),'accepted_leaves_where_old_bound_does_not_prove_admission':needed,
 'certified_common_margin':common_decimal,'critical_leaf':[rows[critical]['L'],rows[critical]['U']],
 'all_integer_supports_and_bin_minima_independently_checked':True,
 'all_branch_and_error_directions_recomputed':True,'all_closed_cells_and_index_seams_covered':True,
 'fresh_leaf_bounds':fresh,'wall_margins':{k:enc(v) for k,v in walls.items()},
 'winding_eta_lower':str(eta),
 'source_bank_sha256':hashlib.sha256(bp.read_bytes()).hexdigest(),
 'primary_result_sha256':hashlib.sha256(rp.read_bytes()).hexdigest(),
 'scope':'The complete spatial conclusion is conditional only on the separate matching strong weighted Gram source and the proved transport/recovery lemmas. This checker does not infer source Gram positivity from V<1 or sampled source corners.'}
p=OUT/'independent_stronger_cover.json';p.write_text(json.dumps(out,indent=2)+'\n')
print('PASS',heat,deltaq,mixq,':',len(rows),'closed leaves; fresh common margin >',common_decimal,'>',floorq)
print('constrained-core leaves',sum(active),'; old bound insufficient on',needed,'accepted leaves')
print('critical leaf',out['critical_leaf'],'; all four natural-index walls and winding gate pass')
print('receipt',p)
