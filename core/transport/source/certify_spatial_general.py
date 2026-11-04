#!/usr/bin/env python3
"""Fresh closed spatial certificate with complete source reconstruction and weighted recovery.

All source coefficients, rough weights, inverse coefficients and complete
inverse defect are rebuilt. No previous arrays or receipts are read.
The strong source Gram inequality at the same heat/delta/mix is a separate
premise. The exact parameters are recorded in the source bank and receipt.
"""
import sys
if not __debug__ or sys.flags.optimize:
 raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
from time import monotonic
import argparse,hashlib,json
import flint
from flint import arb,ctx
ctx.prec=192
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--heat',default='156821/1000000')
ap.add_argument('--delta',required=True)
ap.add_argument('--mix',required=True)
ap.add_argument('--floor',default='1/790')
ap.add_argument('--anchor-index',type=int,default=0)
ap.add_argument('--start-index',type=int,required=True)
ap.add_argument('--stop-index',type=int,required=True)
ap.add_argument('--output',required=True,type=Path)
ap.add_argument('--tail-index',type=int,default=2400000)
ap.add_argument('--wall',type=int,default=72382294738709)
ap.add_argument('--recovery',choices=['ordinary','constrained'],default='ordinary')
args=ap.parse_args();OUT=args.output.resolve();OUT.mkdir(parents=True,exist_ok=True)
heat=F(args.heat);deltaq=F(args.delta);mixq=F(args.mix);floorq=F(args.floor)
assert 0<heat<=F(1,5) and 0<deltaq<1 and 0<mixq<=1 and floorq>0
X,C,H,W=6000000185827,690988,args.tail_index,args.wall
assert args.anchor_index==0 or C<args.anchor_index<H
assert C<=args.start_index<args.stop_index<=H
assert not args.anchor_index or args.start_index>=args.anchor_index

def q(v):
 v=F(v);return arb(v.numerator)/v.denominator

def enc(v):return v.str(90,more=True)

a=q(heat);b=q(F(1,5));delta=q(deltaq);mix=q(mixq);floor=q(floorq)
def c(x):
 x=arb(x);dd=1+x*x
 return (dd.sqrt()/(4*arb.pi())).log()/4-1/(2*dd)

anchor_x=arb(X) if args.anchor_index==0 else 4*arb.pi()*(args.anchor_index**2-b/16)
cX=c(anchor_x);sigma=arb(1)/2+a*cX
fibres={};smooth={};start=monotonic()
for n in range(1,C+1):
 r=n;parity=0
 for p in (2,3,5,7):
  while r%p==0:r//=p;parity^=1
 lg=arb(n).log();an=(a*lg*lg/4-sigma*lg).exp()
 if r not in fibres:fibres[r]=[arb(0),arb(0),0]
 fibres[r][0]+=an;fibres[r][1]+=(-an if parity else an);fibres[r][2]+=1
 if r==1:smooth[n]=an
 if n%200000==0:print('SOURCE',n,'seconds',round(monotonic()-start,2),flush=True)
assert sum(row[2] for row in fibres.values())==C
assert len(fibres)-1==157939 and len(smooth)==1160
P1,M1,_=fibres[1];assert P1>0 and M1>0
vstar=delta*(mix/P1**2+(1-mix)/M1**2).sqrt()
rough_total=arb(0);bins={};phase_P_cost=arb(0);phase_M_cost=arb(0);rough_P_total=arb(0);rough_absM_total=arb(0)
for r,(P,M,count) in fibres.items():
 if r==1:continue
 v=(mix*(P/P1)**2+(1-mix)*(M/M1)**2).sqrt();assert v>0
 rough_total+=v;phase_P_cost+=P*P/v;phase_M_cost+=M*M/v;rough_P_total+=P;rough_absM_total+=abs(M)
 e=r.bit_length()-1;index=16*e+(16*r//(1<<e))-16
 if index not in bins:bins[index]=[r,arb(0),0,0]
 bins[index][0]=min(bins[index][0],r);bins[index][1]+=v
 bins[index][2]+=1;bins[index][3]+=r
assert len(bins)==224
assert sum(v[2] for v in bins.values())==len(fibres)-1
assert sum(v[3] for v in bins.values())==sum(fibres)-1
V=rough_total+vstar;h=delta*(V/vstar).sqrt()
assert V>0 and vstar>0 and h>0
phase_G0=P1*P1-delta*delta*V/vstar-V*phase_P_cost
phase_Gpi=M1*M1-delta*delta*V/vstar-V*phase_M_cost
print('PHASE_SCREEN G0',phase_G0,'Gpi',phase_Gpi,'necessary_delta_ceiling0',P1-rough_P_total,flush=True)

inverse={}
for d in sorted(n for n in smooth if n<=128):
 inverse[d]=arb(1) if d==1 else -sum((value*smooth[d//e] for e,value in inverse.items() if d%e==0),arb(0))
assert len(inverse)==53
product={}
for d,lam in inverse.items():
 for n,an in smooth.items():
  m=d*n;product[m]=product.get(m,arb(0))+lam*an
assert product[1]==1
# These fixed nonnegative upper coefficients make monotonicity explicit.
inv_abs={d:abs(value).upper() for d,value in inverse.items()}
defect_abs={m:abs(value).upper() for m,value in product.items() if m!=1}
assert all(v>=0 for v in inv_abs.values()) and all(v>=0 for v in defect_abs.values())
assert inv_abs[1]==1
inv0=sum(inv_abs.values(),arb(0));defect0=sum(defect_abs.values(),arb(0))
assert inv0>0 and defect0<1
bin_terms=[(arb(r).log(),value) for r,value,_,_ in bins.values()]
inv_terms=[(arb(d).log(),value) for d,value in inv_abs.items()]
defect_terms=[(arb(m).log(),value) for m,value in defect_abs.items()]
print('CORE',len(smooth),'inverse',len(inverse),'complete_product',len(product),'defect0',enc(defect0),'E_l1_0',enc(inv0),flush=True)
print('WEIGHTS',args.heat,args.delta,args.mix,'V',enc(V),'vstar',enc(vstar),'h',enc(h),flush=True)

bank={
 'heat':str(heat),'upper_heat':'1/5','delta':str(deltaq),'mix':str(mixq),
 'X':X,'C':C,'H':H,'W':W,'precision_bits':ctx.prec,'python_flint':flint.__version__,'FLINT':flint.__FLINT_VERSION__,
 'anchor_index':args.anchor_index,'source_x_formula':str(X) if args.anchor_index==0 else f'4*pi*({args.anchor_index}^2-1/80)',
 'source_x':enc(anchor_x),'source_c':enc(cX),'start_index':args.start_index,'stop_index':args.stop_index,
 'phase_G0':enc(phase_G0),'phase_Gpi':enc(phase_Gpi),'necessary_delta_ceiling0':enc(P1-rough_P_total),'necessary_delta_ceilingpi':enc(M1-rough_absM_total),'P1':enc(P1),'M1':enc(M1),'vstar':enc(vstar),'rough_total':enc(rough_total),'V':enc(V),'h':enc(h),
 'source_coefficient_count':C,'nonunit_rough_fibres':len(fibres)-1,'smooth_source_count':len(smooth),
 'inverse_count':len(inverse),'full_inverse_product_support':len(product),'inverse_defect_constant':0,
 'inverse_abs_upper':[[d,enc(v)] for d,v in sorted(inv_abs.items())],
 'defect_abs_upper':[[m,enc(v)] for m,v in sorted(defect_abs.items())],
 'bins':[[i,r,enc(v),count,total] for i,(r,v,count,total) in sorted(bins.items())],
 'inverse_l1_at_zero':enc(inv0),'defect_l1_at_zero':enc(defect0),
 'scope':'Fresh exact-source enclosures. The full inverse defect is retained, including enclosure residue in coefficients that vanish algebraically.'}
bank_path=OUT/'source_bank.json';bank_path.write_text(json.dumps(bank,indent=2)+'\n')

cache={}
def recovered_at(L):
 if L in cache:return cache[L]
 xL=arb(X) if L==C else 4*arb.pi()*(L*L-b/16)
 cc=c(xL);s=arb(0) if (L==C and args.anchor_index==0) or L==args.anchor_index else a*(cc-cX)
 assert s>=0
 rawq=sum((v*(-2*s*lg).exp() for lg,v in bin_terms),arb(0))
 qbin=rawq/V
 assert qbin>=0 and qbin<1
 old_recovery=h*(1-qbin).sqrt()
 threshold=h/(1-qbin).sqrt()
 inverse_norm=sum((v*(-s*lg).exp() for lg,v in inv_terms),arb(0))
 defect=sum((v*(-s*lg).exp() for lg,v in defect_terms),arb(0))
 assert inverse_norm>0 and 0<=defect<1
 core=(1-defect)/inverse_norm
 assert core>0
 active=args.recovery=='constrained' and bool(core>threshold)
 if active:
  assert core>h
  recovery=core-qbin.sqrt()*(core*core-h*h).sqrt()
 else:recovery=old_recovery
 assert recovery>0
 result=(cc,s,qbin,recovery,old_recovery,core,defect,inverse_norm,threshold,active)
 cache[L]=result;return result

def integral(U,cc):
 sig=arb(1)/2+a*cc;B0=sig-1;root=a.sqrt()
 factor=arb.pi().sqrt()/root*(-B0*B0/a).exp()
 return factor*(((a*arb(U).log()/2-B0)/root).erfi()-((a*arb(C).log()/2-B0)/root).erfi())

def evaluate(L,U,seed,depth):
 cc,s,qbin,recovery,old_recovery,core,defect,inverse_norm,threshold,active=recovered_at(L)
 debit=integral(U,cc);margin=recovery-debit
 density=-arb(1)/2+a*(arb(U).log()/2-cc);heat_gap=4*cc-arb(U).log()
 assert density<0 and heat_gap>0
 return {'seed':seed,'depth':depth,'L':L,'U':U,'s':enc(s),
 'q_bin_enclosure':enc(qbin),'old_recovery':enc(old_recovery),'core_lower':enc(core),'defect_upper':enc(defect),'inverse_norm_upper':enc(inverse_norm),'branch_threshold':enc(threshold),'uses_constrained_core_branch':active,'recovery':enc(recovery),'entrant_debit':enc(debit),'margin':enc(margin),
 'density_log_derivative':enc(density),'forward_heat_gap':enc(heat_gap),'passes':bool(margin>floor)}

original_edges=[690988,791551,892114,992677,1093240,1193803,1294366,1394929,1495493,1596056,1696619,1797182,1897746,2098872,2299999]
edges=[args.start_index]+[x for x in original_edges if args.start_index<x<args.stop_index]+[args.stop_index]
rows=[];attempts=[];points=[];failures=[];splits=0
for seed,(L,U) in enumerate(zip(edges,edges[1:])):
 todo=[(L,U,0)]
 while todo:
  lo,hi,depth=todo.pop();row=evaluate(lo,hi,seed,depth);attempts.append(row)
  if row['passes']:
   rows.append(row)
   print('LEAF',lo,hi,'depth',depth,'margin',row['margin'],flush=True)
  else:
   point=evaluate(lo,lo,seed,depth);points.append(point)
   if not point['passes']:
    failures.append({'reason':'current sufficient pointwise bound below admission','interval':row,'point':point})
    print('POINTWISE_FAILURE',lo,point['margin'],flush=True);break
   if hi-lo<=1 or depth>=20:
    failures.append({'reason':'integer refinement limit','interval':row,'point':point});break
   mid=(lo+hi)//2;assert lo<mid<hi
   todo.extend([(mid,hi,depth+1),(lo,mid,depth+1)]);splits+=1
 if failures:break
rows.sort(key=lambda r:(r['L'],r['U']))
result={'heat':str(heat),'upper_heat':'1/5','delta':str(deltaq),'mix':str(mixq),'floor':str(floorq),
 'anchor_index':args.anchor_index,'source_x_formula':bank['source_x_formula'],'start_index':args.start_index,'stop_index':args.stop_index,
 'X':X,'C':C,'H':H,'W':W,'precision_bits':ctx.prec,'initial_edges':edges,
 'leaf_count':len(rows),'split_count':splits,'attempt_count':len(attempts),'max_depth':max((r['depth'] for r in rows),default=0),
 'leaves':rows,'attempts':attempts,'diagnostic_points':points,'failures':failures,
 'all_pass':not failures and len(rows)>=len(edges)-1 and all(r['passes'] for r in rows),
 'source_bank_sha256':hashlib.sha256(bank_path.read_bytes()).hexdigest(),'seconds':monotonic()-start,
 'recovery_method':args.recovery,'constrained_core_leaf_count':sum(row['uses_constrained_core_branch'] for row in rows),
 'scope':'Closed spatial lower bound conditional on the separate matching strong Gram inequality at these exact heat/delta/mix parameters. No global endpoint conclusion is claimed here.'}
(OUT/'simple_spatial.json').write_text(json.dumps(result,indent=2)+'\n')
print('RESULT',result['all_pass'],'leaves',len(rows),'splits',splits,'seconds',result['seconds'],flush=True)
assert result['all_pass'], 'The selected-recovery spatial lower-bound cover is incomplete'
