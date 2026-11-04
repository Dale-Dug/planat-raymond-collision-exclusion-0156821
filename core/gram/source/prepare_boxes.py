#!/usr/bin/env python3
"""Prepare exact fixed-point jets from freshly rebuilt Arb Fourier enclosures.
Proves every integer range before the signed128-bit native accumulation.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import gzip,json,itertools,math,argparse,hashlib
from pathlib import Path
from flint import arb,ctx
ctx.prec=160
ROOT=Path(__file__).resolve().parent;parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True,type=Path);parser.add_argument('--geometry',required=True,type=Path);args=parser.parse_args();OUT=args.output.resolve();S=1<<44
F=json.load(gzip.open(OUT/'fourier_arb_enclosures.json.gz','rt'));shape=F['shape'];off=F['offset'];bits=F['scale_bits'];den=1<<bits
A=[v for d in range(4) for v in itertools.product(range(d+1),repeat=4) if sum(v)==d];D=[sum(x) for x in A];assert len(A)==35
A4=[v for v in itertools.product(range(5),repeat=4) if sum(v)==4];assert len(A4)==35
rows={int(i):(int(lo),int(hi)) for i,lo,hi in F['rows']}
def coord(i):
 kk=[]
 for s in reversed(shape):kk.append(i%s);i//=s
 return tuple(x-o for x,o in zip(reversed(kk),off))
K=[];B=[];Bmax=[];zero_idx=None;tau=0
for i,(lo,hi) in rows.items():
 k=coord(i)
 if all(x==0 for x in k):zero_idx=i;continue
 first=next(x for x in k if x)
 if first<0:continue
 assert rows[math.prod(shape)-1-i]==(lo,hi),'Arb enclosures lost exact symmetry'
 if max(abs(lo),abs(hi))*10**10<=den:
  tau+=2*max(abs(lo),abs(hi));continue
 # b_k=2*c_k; floor its exact interval midpoint at44bits.
 b=(lo+hi)//(1<<(bits-44));blo=2*lo;bhi=2*hi
 assert abs(b*den-blo*S)<2*den and abs(b*den-bhi*S)<2*den
 K.append(k);B.append(b);Bmax.append(2*max(abs(lo),abs(hi)))
assert len(K)>0 and zero_idx is not None
# Choose the exact angular lattice from the final geometry, rather than
# assuming every coordinate stops at depth five.
L=json.loads(args.geometry.read_text());L=L.get('leaves',L) if isinstance(L,dict) else L
assert len(L)>0 and all(len(box)==4 for box in L)
depth=max(5,max(int(d) for box in L for d,m in box));assert depth<=12
Q=1<<(depth+1)
trig=[]
for trigfn in ['cos','sin']:
 vals=[]
 for q in range(Q):
  z=(arb.pi()*q/(1<<depth));z=z.cos() if trigfn=='cos' else z.sin()
  v=(z*S).mid().floor().fmpz();v=int(v)
  assert abs(z-arb(v)/S)<arb(2)/S
  vals.append(v)
 trig.append(vals)
weights=[];sumabs=[0]*35;sumk=[0]*35;maxweight=0
for k,b in zip(K,B):
 rr=[]
 for ai,a in enumerate(A):
  kp=math.prod(k[j]**a[j] for j in range(4));w=b*kp;maxweight=max(maxweight,abs(w));sumabs[ai]+=abs(w);sumk[ai]+=abs(kp);rr.append(w)
 weights.append(rr)
assert maxweight<(1<<63)
maxtrig=max(abs(x) for tab in trig for x in tab);maxacc=max(sumabs)*maxtrig
assert maxacc<(1<<127)
# Fourier quantisation and trigonometric quantisation give rigorous errors
# |true jet - exact fixed-point sum/S^2| <= (2*S*sum |k^alpha| +2*sum |b_fixed k^alpha|)/S^2.
errnums=[2*S*sumk[j]+2*sumabs[j] for j in range(35)]
M4=[sum(m*math.prod(abs(k[j])**a[j] for j in range(4)) for k,m in zip(K,Bmax)) for a in A4]
# Exact coverage without an exponentially large occupancy array. All boxes
# lie in the unit cube; their interiors are pairwise disjoint and their exact
# dyadic volumes sum to one. Their finite union is closed, so no boundary
# point can be omitted either (a nonempty relative-open complement would
# have positive four-dimensional volume).
rectangles=[];total_volume=0
for box in L:
 intervals=[];volume=1
 for d,m in box:
  assert isinstance(d,int) and isinstance(m,int) and 0<=d<=depth and 0<=m<1<<d
  step=1<<(depth-d);intervals.append((m*step,(m+1)*step));volume*=step
 rectangles.append(intervals);total_volume+=volume
assert total_volume==1<<(4*depth)
active=[];pair_checks=0
for i in sorted(range(len(rectangles)),key=lambda i:rectangles[i][0][0]):
 r=rectangles[i];active=[j for j in active if rectangles[j][0][1]>r[0][0]]
 for j in active:
  s=rectangles[j];pair_checks+=1
  assert not all(r[a][0]<s[a][1] and s[a][0]<r[a][1] for a in (1,2,3)),(i,j,'overlapping interiors')
 active.append(i)
phase_bound=max(sum(abs(x) for x in k) for k in K)*(Q-1)
assert phase_bound<1<<63
with (OUT/'exact_jet_inputs.txt').open('w') as f:
 f.write(f'{len(K)} {len(L)} 35 {Q}\n');f.write(' '.join(map(str,D))+'\n')
 for tab in trig:f.write(' '.join(map(str,tab))+'\n')
 for k,w in zip(K,weights):f.write(' '.join(map(str,(*k,*w)))+'\n')
 for box in L:f.write(' '.join(str((2*m+1)*(1<<(depth-d))) for d,m in box)+'\n')
meta={'heat_t':F['heat_t'],'delta':F['delta'],'mixing':F['mixing'],'X':F['X'],'source_x_definition':F['source_x_definition'],'N':F['N'],'geometry_sha256':hashlib.sha256(args.geometry.read_bytes()).hexdigest(),'fourier_enclosures_sha256':hashlib.sha256((OUT/'fourier_arb_enclosures.json.gz').read_bytes()).hexdigest(),'scale_bits':44,'fourier_scale_bits':bits,'multiindices':A,'degree4_multiindices':A4,'jet_error_numerators':list(map(str,errnums)),'fourth_moment_numerators':list(map(str,M4)),'discarded_tau_numerator':str(tau),'constant_coefficient':list(map(str,rows[zero_idx])),'leaves':L,'modes':len(K),'max_abs_int64_weight':str(maxweight),'max_abs_int128_accumulator_bound':str(maxacc),'exact_elementary_cells':total_volume,'coverage_method':'Exact dyadic total volume and sweep verification of pairwise disjoint interiors; finite union of closed boxes','coverage_pair_comparisons':pair_checks,'max_dyadic_depth':depth,'angular_grid_size':Q,'max_abs_int64_phase_sum_bound':str(phase_bound),'trig_error_bound':'2^-43','individual_b_coefficient_error_bound':'2^-43'}
(OUT/'exact_jet_metadata.json').write_text(json.dumps(meta,indent=2))
print(json.dumps({k:v for k,v in meta.items() if k not in ['leaves','multiindices','degree4_multiindices','jet_error_numerators','fourth_moment_numerators']},indent=2))
