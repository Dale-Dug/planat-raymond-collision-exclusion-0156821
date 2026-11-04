#!/usr/bin/env python3
"""Independent Arb reconstruction of the exact bank767 source, all Fourier coefficients.
No saved moment, coefficient or weight array is used as input. The archived binary64
array is read only after reconstruction to quantify its error. No positivity or
heat-flow conclusion is implied by reconstruction alone.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import os,time,json,math,gzip,hashlib,argparse
from fractions import Fraction
from pathlib import Path
import numpy as np
from flint import arb,arb_poly,ctx
ctx.prec=160
ROOT=Path(__file__).resolve().parent
parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--heat',required=True,type=Fraction);parser.add_argument('--delta',required=True,type=Fraction);parser.add_argument('--mixing',required=True,type=Fraction);parser.add_argument('--source-anchor-level',type=int);parser.add_argument('--output',required=True,type=Path);parser.add_argument('--compare-float',type=Path);args=parser.parse_args();assert args.heat>0 and args.delta>0 and 0<args.mixing<1;hn,hd=args.heat.numerator,args.heat.denominator;dn,dd=args.delta.numerator,args.delta.denominator;mn,md=args.mixing.numerator,args.mixing.denominator;args.heat=str(args.heat);args.delta=str(args.delta);args.mixing=str(args.mixing);OUT=args.output.resolve();OUT.mkdir(parents=True,exist_ok=True)
T0=time.time()
def log(s):print(f'[{time.time()-T0:.2f}s] {s}',flush=True)
N=690988;X=6000000185827;prec=ctx.prec
n=np.arange(1,N+1,dtype=np.int64);rough=n.copy();exps=np.zeros((N,4),dtype=np.int16)
for j,p in enumerate((2,3,5,7)):
 while True:
  m=rough%p==0
  if not m.any():break
  rough[m]//=p;exps[m,j]+=1
smooth=(n[rough==1]).tolist();small=[x for x in smooth if x<=128]
mx=exps.max(axis=0);emx=exps[np.array(small)-1].max(axis=0);shape=tuple(map(int,2*(mx+emx)+1));strides=np.array([shape[1]*shape[2]*shape[3],shape[2]*shape[3],shape[3],1],dtype=np.int64)
codes=exps@strides;gc=int(mx@strides);ec=int(emx@strides)
zero=arb(0);one=arb(1);t=arb(hn)/hd;delta=arb(dn)/dd;mix=arb(mn)/md
source_x_definition={'kind':'exact_integer','value':X};source_x=arb(X)
if args.source_anchor_level is not None:
 assert args.source_anchor_level>0
 source_x_definition={'kind':'four_pi_times_L_squared_minus_one_eightieth','L':args.source_anchor_level,'formula':'4*pi*(L^2-1/80)'}
 source_x=4*arb.pi()*(arb(args.source_anchor_level)**2-one/80)
 X=source_x_definition
c=((source_x**2+1).sqrt()/(4*arb.pi())).log()/4-one/(2*(source_x**2+1))
aa=[zero]*(N+1);P=[zero]*(N+1);M=[zero]*(N+1)
sgns=1-2*(exps.sum(axis=1)%2)
for i,r,s in zip(n.tolist(),rough.tolist(),sgns.tolist()):
 l=arb(i).log();a=(t*l*l/4-(one/2+t*c)*l).exp();aa[i]=a;P[r]+=a;M[r]+=s*a
log(f'Exact inputs rebuilt ({N} coefficients), P1={P[1]}, M1={M[1]}')
assert P[1]>0 and M[1]>0
rough_ids=[int(i) for i in np.unique(rough) if i>1]
v={}
for r in rough_ids:v[r]=(mix*(P[r]/P[1])**2+(one-mix)*(M[r]/M[1])**2).sqrt();assert v[r]>0
vs=(mix*(delta/P[1])**2+(one-mix)*(delta/M[1])**2).sqrt();W=sum(v.values(),vs)
Bg=P[1]**2+W*sum((P[r]**2/v[r] for r in rough_ids),delta**2/vs)
log(f'All {len(v)} weights rebuilt; W={W}; total unsigned Gram pair mass={Bg}')
# Exact two-phase tests and a necessary feasibility bound for this entire
# positive-weight strong-Gram family. No alternative delta is used here.
Gzero=2*P[1]**2-Bg
Gpi=M[1]**2-W*sum((M[r]**2/v[r] for r in rough_ids),delta**2/vs)
rough_weight_sum=W-vs;delta_slope=vs/delta
dual_ceiling=(one-rough_weight_sum)/delta_slope
dual_average=mix*Gzero/P[1]**2+(one-mix)*Gpi/M[1]**2
assert abs(dual_average-(one-W**2))<one/(10**35)
phase_tests={'theta_zero_G_arb':str(Gzero),'theta_pi_all_G_arb':str(Gpi),'weighted_normalized_G_average_arb':str(dual_average),'one_minus_W_squared_arb':str(one-W**2),'rough_weight_sum_arb':str(rough_weight_sum),'synthetic_weight_per_delta_arb':str(delta_slope),'necessary_delta_ceiling_arb':str(dual_ceiling),'W_strictly_greater_than_one':bool(W>1),'delta_used':args.delta,'mixing':args.mixing,'scope':'Exact phase tests at the stated source time. W>1 is a dual obstruction to any positive weights of this strong-Gram form simultaneously passing theta=0 and theta=(pi,pi,pi,pi). The delta ceiling is necessary, not a sufficient new certificate.'}
(OUT/'two_phase_obstruction.json').write_text(json.dumps({'heat_t':args.heat,'X':X,'source_x_definition':source_x_definition,'source_x_arb':str(source_x),'N':N,**phase_tests},indent=2))
log('TWO_PHASE_TESTS '+json.dumps(phase_tests))
# No floating error ledger or fixed unsigned-mass cap is used here.
order=np.argsort(rough,kind='stable');sr=rough[order];bounds=np.r_[0,np.flatnonzero(np.diff(sr))+1,N]
G={};pairs=0
for b,e in zip(bounds[:-1].tolist(),bounds[1:].tolist()):
 ids=(order[b:e]+1).tolist();rid=int(sr[b]);factor=one if rid==1 else -W/v[rid]
 cs=codes[np.array(ids)-1].tolist();av=[aa[i] for i in ids]
 for j,(cj,aj) in enumerate(zip(cs,av)):
  fj=factor*aj
  for k in range(j,len(ids)):
   key=abs(cj-cs[k]);term=fj*av[k];G[key]=G.get(key,zero)+term;pairs+=1
 if e>=N or (e//100000)!=(b//100000):log(f'Gram scatter through {e}/{N} terms; {pairs} unordered pairs; {len(G)} half frequencies')
G[0]-=W*delta**2/vs
lam={1:one}
for d in small[1:]:lam[d]=-sum((lam[q]*aa[d//q] for q in lam if d%q==0),zero)
Ezero=sum(lam.values(),zero);Epi=sum((lam[d]*int(sgns[d-1]) for d in small),zero)
phase_tests.update({'theta_zero_E_arb':str(Ezero),'theta_pi_all_E_arb':str(Epi),'theta_zero_T_arb':str(Ezero**2*Gzero),'theta_pi_all_T_arb':str(Epi**2*Gpi)})
(OUT/'two_phase_obstruction.json').write_text(json.dumps({'heat_t':args.heat,'X':X,'source_x_definition':source_x_definition,'source_x_arb':str(source_x),'N':N,**phase_tests},indent=2))
EG={}
for i,d in enumerate(small):
 for u in small[i:]:
  key=abs(int(codes[d-1])-int(codes[u-1]));EG[key]=EG.get(key,zero)+lam[d]*lam[u]
glist=[zero]*(2*gc+1);elist=[zero]*(2*ec+1)
for k,val in G.items():glist[gc+k]=val;glist[gc-k]=val
for k,val in EG.items():elist[ec+k]=val;elist[ec-k]=val
log(f'Arb polynomial product starting: G {len(glist)}, E {len(elist)}; Gram half support {len(G)}, E half support {len(EG)}')
gpoly=arb_poly(glist);epoly=arb_poly(elist);tp=gpoly*epoly
log(f'Arb polynomial product done: {len(tp)} coefficients')
assert len(tp)<=math.prod(shape)
# Integer combinatorial support, independently regenerated from exact exponent vectors.
gsupp=np.zeros(tuple(2*mx+1),dtype=bool);esupp=np.zeros(tuple(2*emx+1),dtype=bool)
S=exps[np.array(smooth)-1];E=exps[np.array(small)-1]
for a in S:gsupp[tuple((a-S+mx).T)]=True
for a in E:esupp[tuple((a-E+emx).T)]=True
support=np.zeros(shape,dtype=bool)
for sh in np.argwhere(esupp):support[tuple(slice(int(q),int(q)+int(sz)) for q,sz in zip(sh,gsupp.shape))]|=gsupp
idxs=np.flatnonzero(support.ravel());assert len(idxs)==132901
old=np.load(args.compare_float)['T'].ravel() if args.compare_float else None;maxerr=zero;maxrad=zero;maxindex=-1
rows=[];SCALE=1<<80
for i in idxs.tolist():
 coeff=tp[i]
 if old is not None:
  diff=abs(coeff-arb(float(old[i])))
  if diff.upper()>maxerr.upper():maxerr=diff;maxindex=i
  assert diff<arb('1e-12'),(i,diff)
 if coeff.rad()>maxrad:maxrad=coeff.rad()
 lo=(coeff*SCALE).lower().floor().fmpz();hi=(coeff*SCALE).upper().ceil().fmpz();assert lo is not None and hi is not None
 rows.append([i,str(lo),str(hi)])
comparison_text=str(maxerr) if old is not None else 'not requested'
log(f'All {len(rows)} exact Fourier coefficients enclosed; optional stored coefficient comparison={comparison_text}; largest Arb radius={maxrad}')
with gzip.open(OUT/'weight_and_inverse_arb_enclosures.json.gz','wt') as f:
 json.dump({'heat_t':args.heat,'X':X,'source_x_definition':source_x_definition,'source_x_arb':str(source_x),'N':N,'delta':args.delta,'mixing':args.mixing,'scale_bits':80,'vstar':[str((vs*SCALE).lower().floor().fmpz()),str((vs*SCALE).upper().ceil().fmpz())], 'W':[str((W*SCALE).lower().floor().fmpz()),str((W*SCALE).upper().ceil().fmpz())], 'weights':[[r,str((v[r]*SCALE).lower().floor().fmpz()),str((v[r]*SCALE).upper().ceil().fmpz())] for r in rough_ids], 'inverse':[[d,str((lam[d]*SCALE).lower().floor().fmpz()),str((lam[d]*SCALE).upper().ceil().fmpz())] for d in small]},f,separators=(',',':'))
with gzip.open(OUT/'fourier_arb_enclosures.json.gz','wt') as f:json.dump({'heat_t':args.heat,'X':X,'source_x_definition':source_x_definition,'source_x_arb':str(source_x),'N':N,'delta':args.delta,'mixing':args.mixing,'precision_bits':prec,'scale_bits':80,'shape':shape,'offset':list(map(int,mx+emx)),'rows':rows},f,separators=(',',':'))
report={'status':'PASS_FRESH_ARB_ALL_FOURIER_COEFFICIENTS','precision_bits':prec,'N':N,'X':X,'source_x_definition':source_x_definition,'source_x_arb':str(source_x),'heat_t':args.heat,'delta':args.delta,'mixing':args.mixing,'source_terms':N,'source_smooth_terms':len(smooth),'rough_fibres':len(v),'inverse_terms':len(lam),'unordered_Gram_pairs':pairs,'G_support':int(gsupp.sum()),'E_support':int(esupp.sum()),'T_structural_support':len(idxs),'P1_arb':str(P[1]),'M1_arb':str(M[1]),'W_arb':str(W),'unsigned_Gram_pair_mass_arb':str(Bg),'maximum_stored_coefficient_error_arb':str(maxerr) if old is not None else None,'maximum_error_index':maxindex,'maximum_Fourier_ball_radius':str(maxrad),'individually_proved_error_bound':'1e-12' if old is not None else None,'runtime_seconds':time.time()-T0,'environment':{'python_flint':'0.9.0','arb_precision':prec},'limitations':'Certifies Fourier reconstruction and comparison only; closed-box positivity and analytic transfer are separate obligations.'}
(OUT/'arb_gram_report.json').write_text(json.dumps(report,indent=2));log(json.dumps(report,indent=2))
