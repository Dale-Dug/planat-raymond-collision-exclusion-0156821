#!/usr/bin/env python3
"""Certify all frozen CLOSED boxes from exact integer jets and Arb arithmetic.
This source-level positivity result is not an analytic heat-flow certification.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import json,math,itertools,time,hashlib,argparse
from pathlib import Path
from fractions import Fraction
from flint import arb,ctx
ctx.prec=160
R=Path(__file__).resolve().parent;parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True,type=Path);parser.add_argument('--heat',required=True,type=Fraction);parser.add_argument('--delta',required=True,type=Fraction);parser.add_argument('--mixing',required=True,type=Fraction);parser.add_argument('--source-anchor-level',type=int);args=parser.parse_args();O=args.output.resolve();M=json.loads((O/'exact_jet_metadata.json').read_text());A=M['multiindices'];A4=M['degree4_multiindices'];S=1<<M['scale_bits'];F=1<<M['fourier_scale_bits'];den=S*S
assert args.heat>0 and args.delta>0 and 0<args.mixing<1
assert M['heat_t']==str(args.heat) and M['delta']==str(args.delta) and M['mixing']==str(args.mixing)
expected_x_definition={'kind':'exact_integer','value':6000000185827}
expected_X=6000000185827
if args.source_anchor_level is not None:
 assert args.source_anchor_level>0
 expected_x_definition={'kind':'four_pi_times_L_squared_minus_one_eightieth','L':args.source_anchor_level,'formula':'4*pi*(L^2-1/80)'}
 expected_X=expected_x_definition
assert M['X']==expected_X and M['source_x_definition']==expected_x_definition and M['N']==690988
assert M['fourier_enclosures_sha256']==hashlib.sha256((O/'fourier_arb_enclosures.json.gz').read_bytes()).hexdigest()
N=int(M['modes']);L=M['leaves'];errs=[int(x) for x in M['jet_error_numerators']];m4=[int(x) for x in M['fourth_moment_numerators']];tau=arb(int(M['discarded_tau_numerator']))/F
lo,hi=map(int,M['constant_coefficient']);c0=arb(lo+hi)/(2*F)+arb(0,arb(hi-lo)/(2*F))
raw=[]
for line in (O/'exact_jets.txt').read_text().splitlines():
 z=list(map(int,line.split()));assert z[0]==len(raw) and len(z)==36;raw.append(z[1:])
assert len(raw)==len(L)
# Independent Python exact-sum crosschecks of the compiled128-bit accumulator.
with (O/'exact_jet_inputs.txt').open() as f:
 n,b,j,Q=map(int,f.readline().split());assert n==N and b==len(L) and j==len(A)==35 and Q==M['angular_grid_size'];degrees=list(map(int,f.readline().split()));co=list(map(int,f.readline().split()));si=list(map(int,f.readline().split()));assert len(co)==len(si)==Q;terms=[]
 for k in range(n):z=list(map(int,f.readline().split()));terms.append((z[:4],z[4:]))
 odds=[list(map(int,f.readline().split())) for _ in range(b)];assert not f.read().strip()
# A deterministic stratified control of the native implementation: every exact
# four-coordinate depth pattern, and the first/middle/last row at each maximum
# depth. Universal correctness still follows from the range proofs and the
# common integer loop; these checks do not stand in for that proof.
patterns={};by_depth={}
for i,box in enumerate(L):
 ds=tuple(d for d,m in box);patterns.setdefault(ds,i);by_depth.setdefault(max(ds),[]).append(i)
samples={0,len(L)//2,len(L)-1}|set(patterns.values())
for group in by_depth.values():samples.update((group[0],group[len(group)//2],group[-1]))
samples.update(by_depth[max(by_depth)])
cache={};receipt=[];minimum=None;critical=-1
for i,(box,nums) in enumerate(zip(L,raw)):
 ds=tuple(int(x[0]) for x in box)
 if ds not in cache:
  h=[arb.pi()/(1<<d) for d in ds]
  hp=[math.prod(h[j]**a[j] for j in range(4))/math.prod(math.factorial(e) for e in a) for a in A]
  rem=sum((arb(mm)/F*math.prod(h[j]**a[j] for j in range(4))/math.prod(math.factorial(e) for e in a) for a,mm in zip(A4,m4)),arb(0));cache[ds]=(hp,rem)
 hp,rem=cache[ds]
 jets=[arb(z)/den+arb(0,arb(er)/den) for z,er in zip(nums,errs)];jets[0]+=c0
 bound=jets[0].lower()-tau-rem-sum((abs(v).upper()*p for v,p in zip(jets[1:],hp[1:])),arb(0))
 assert bound>arb(1)/1000000,(i,bound)
 lower=bound.lower()
 if minimum is None or lower<minimum:minimum=lower;critical=i
 receipt.append([i,str((lower*(1<<80)).floor().fmpz())])
samples.add(critical)
sample_indices=tuple(sorted(samples))
for index in sample_indices:
 totals=[0]*35
 for k,w in terms:
  q=sum(x*y for x,y in zip(k,odds[index]))%Q;tr=(co[q],-si[q],-co[q],si[q])
  for a in range(35):totals[a]+=w[a]*tr[degrees[a]]
 assert totals==raw[index],index
print('PASS independent Python integer jet crosschecks, all maximum-depth rows, critical row, and depth-stratified rows:',sample_indices,flush=True)
print('PASS all',len(L),'directed Arb box bounds; minimum=',minimum,'at',critical,flush=True)
res={'status':'PASS_FULL_CLOSED_TORUS_ARB_POSITIVITY','leaves':len(L),'kept_positive_half_modes':N,'structural_Fourier_frequencies':132901,'covered_elementary_cells':M['exact_elementary_cells'],'Arb_precision_bits':ctx.prec,'fixed_point_bits':44,'Fourier_enclosure_bits':80,'discarded_l1_debit_arb':str(tau),'certified_minimum_lower_bound_arb':str(minimum),'minimum_certified_greater_than':str((minimum*10**12).floor().fmpz())+'/1000000000000','critical_leaf':critical,'critical_geometry':L[critical],'required_threshold':'1e-6','native_int64_max_abs_weight':M['max_abs_int64_weight'],'native_int128_max_abs_sum_bound':M['max_abs_int128_accumulator_bound'],'independent_exact_jet_crosschecks':list(sample_indices),'crosscheck_strategy':'Every leaf at the final maximum depth, the critical lower-bound leaf, one representative of every four-coordinate depth pattern, first/middle/last row at every maximum-depth class, and global first/middle/last','heat_t':str(args.heat),'delta':str(args.delta),'mixing':str(args.mixing),'X':expected_X,'source_x_definition':expected_x_definition,'source_support_cutoff':690988,'proof_scope':f'T(theta)=|E(theta)|²[|F1|²-W sum(r>1)|Fr|²/v_r-W delta²/v_*] >1e-6 on every point of the closed4torus at the stated exact heat time, source_x_definition={expected_x_definition}, support cutoff N=690988. Weighted Cauchy then gives |A(chi)|>{args.delta} on the full prime torus. No claim about polydisc transport, real-jet transfer, global heat flow or Lambda.'}
assert minimum>arb(1)/1000000
res['exact_jet_inputs_sha256']=hashlib.sha256((O/'exact_jet_inputs.txt').read_bytes()).hexdigest();res['exact_jets_sha256']=hashlib.sha256((O/'exact_jets.txt').read_bytes()).hexdigest();res['geometry_sha256']=M['geometry_sha256'];res['fourier_enclosures_sha256']=M['fourier_enclosures_sha256']
res['coverage_method']=M['coverage_method'];res['max_dyadic_depth']=M['max_dyadic_depth'];res['angular_grid_size']=Q;res['max_abs_int64_phase_sum_bound']=M['max_abs_int64_phase_sum_bound']
(O/'arb_closed_boxes_report.json').write_text(json.dumps(res,indent=2));(O/'arb_closed_box_lower_bounds.json').write_text(json.dumps({'heat_t':str(args.heat),'delta':str(args.delta),'mixing':str(args.mixing),'source_x_definition':expected_x_definition,'source_support_cutoff':690988,'scale_bits':80,'rows':receipt},separators=(',',':')))
print(json.dumps(res,indent=2))
