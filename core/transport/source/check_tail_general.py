#!/usr/bin/env python3
"""Independent exact Euler-tail endpoint and physical-conversion checker.

This checker reads only the fresh Euler source receipt; it has no spatial,
source-Gram, delta or mixing input. The separately proved gauge caps are
explicit mathematical premises of the physical conversion.
"""
import sys
if not __debug__ or sys.flags.optimize:
 raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
import argparse,hashlib,json
from flint import arb,ctx
ctx.prec=192
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--heat',required=True)
ap.add_argument('--output',required=True,type=Path)
ap.add_argument('--start-index',type=int,default=2400000)
ap.add_argument('--prefix-count',type=int)
ap.add_argument('--wall',type=int,default=72382294738709)
args=ap.parse_args();OUT=args.output.resolve();A=F(args.heat);B=F(1,5)
assert F(98,625)<=A<=F(1,5)
X,W,C,H,D=6000000185827,args.wall,690988,args.start_index,30030
K=args.prefix_count or H-8767
assert H>=2299999 and D<K<H

def q(x):
 x=F(x);return arb(x.numerator)/x.denominator

def enc(x):return x.str(100,more=True)

def rat(x):return {'numerator':str(x.numerator),'denominator':str(x.denominator)}

ep=OUT/'euler.json';e=json.loads(ep.read_text())
assert e['a']==[A.numerator,A.denominator] and e['upper_time_rational']==[1,5]

def wall(n,t):return 4*arb.pi()*(arb(n)**2-q(t)/16)
walls={
 'X_minus_C_wall_at_a':arb(X)-wall(C,A),
 'C_plus_1_wall_at_b_minus_X':wall(C+1,B)-X,
 'W_minus_H_wall_at_a':arb(W)-wall(H,A),
 'H_plus_1_wall_at_b_minus_W':wall(H+1,B)-W}
assert all(v>0 for v in walls.values())
assert walls['H_plus_1_wall_at_b_minus_W']>arb('0.8678')
eta=F(1,2)-B/F(2*X**2)-B*B*F(22,7)/F(16*X)
assert eta>F(49,100)

mass=F(e['mass_cap']);assert 0<mass<1
assert arb(e['corner'])<q(mass) and arb(e['equilibrium'])<q(mass)
assert e['tail_start_index']==H and e['prefix_count']==K and e['divisor_count']==64
assert e['analytic_endpoint_gates']=='PASS'
a=q(A);b=q(B);U=arb(H).log();eps=arb(1)/(H*H)
sigma=q(F(1,2))+a*(U/2-eps)
qp=[(a*arb(p).log()**2/4-sigma*arb(p).log()).exp() for p in (2,3,5,7,11,13)]
assert all(0<z<1 for z in qp)
assert all(z.overlaps(arb(old)) for z,old in zip(qp,e['qps']))
prodmin=arb(1);prodmax=arb(1);L1=arb(0);Emoment=arb(0)
for p,z in zip((2,3,5,7,11,13),qp):
 prodmin*=1-z;prodmax*=1+z;L1+=z*arb(p).log()/(1-z);Emoment+=z*arb(p).log()/(1+z)
c0=F(500000000001,10**12);e0=F(1,10**24)
Eprime=q(c0)*prodmax*Emoment
ell0=(2*U-eps-4*q(c0)*L1)/(1+2*q(e0))
assert prodmin>q(F(23,50)) and prodmax<q(F(19,10))
assert Eprime<q(F(3,5)) and L1<q(F(9,10))
assert ell0>27 and ell0>arb(D*H).log()
for k,m in enumerate((4,10,30,210,2310,30030),1):
 for n in (m,K):
  v=arb(n).log();assert v*(U/2-eps-v/4)>arb(k)/a
v=arb(6).log();assert v*(U/2-eps-v/4)>1/a
assert -a*U/2+q(F(1,2))+a*eps<0
assert arb(D).log()/4<U/2-eps and U/4>eps
assert 3*a*H**2/4>7*b/2+q(F(3,2))

E0,E1,v,der,P0,debit=F(19,10),F(3,5),F(101,10**8),F(71,10**7),F(27),F(1,500000)
assert e['physical_conversion']['gauge_value_cap']==str(v) and e['physical_conversion']['gauge_derivative_cap']==str(der)
D2=(E0*v/2)**2+(2*(E1*v+E0*der)/P0)**2
Y=F(H)**2
assert 12*(Y-B/16)>Y
assert B/(16*Y-B)<1/Y
assert F(1)/(4*Y)+F(1)/(2*Y**2)<1/Y
assert -F(1,2)+B/Y<0
epsilon=2*B*(F(1)/(4*Y)+F(1)/Y**3)
inflation=mass*(epsilon+epsilon*epsilon/2)
assert debit>inflation and D2<(debit-inflation)**2
j=1-mass-debit;assert j>0
jet=j*j/(F(179,180)**2+F(19,135)**2)
jet_admission=F(e['physical_conversion']['jet_squared_admission'])
assert jet>jet_admission>0
assert e['physical_conversion']['resultant_lower']==str(j)
assert e['physical_conversion']['jet_squared_lower']==str(jet)
wprime=F(1,2)+B*(1/Y+7/Y**2+4/Y**3)/4
tau_inc=7*B/(4*Y**2)
assert wprime<c0 and 7*Y**2-5>0 and 0<tau_inc<e0

out={'status':'PASS_INDEPENDENT_EULER_TAIL_AND_EXACT_PHYSICAL_CONVERSION',
 'a':str(A),'b':str(B),'X':X,'W':W,'C':C,'H':H,
 'wall_margins':{k:enc(v) for k,v in walls.items()},'winding_eta_lower':rat(eta),
 'gauge_value_cap':'101/100000000','gauge_derivative_cap':'71/10000000','mass_cap':str(mass),'corner':e['corner'],'equilibrium':e['equilibrium'],
 'all_qp_phase_and_time_monotonicity_gates_recomputed':True,'fresh_L1':enc(L1),
 'original_L1_bound_9_10_still_holds':bool(L1<q(F(9,10))),'fresh_ell0':enc(ell0),
 'natural_cutoff_sigma_and_density_gates_recomputed':True,'strict_positive_tau_increment':True,
 'physical_conversion':{k:rat(vv) for k,vv in {'debit_squared':D2,'norm_inflation_upper':inflation,
 'debit_cap':debit,'resultant_lower':j,'jet_squared_lower':jet,'jet_admission':jet_admission,
 'wprime_upper':wprime,'wprime_cap':c0,'tau_increment_upper':tau_inc,'tau_increment_cap':e0}.items()},
 'source_receipts':{ep.name:hashlib.sha256(ep.read_bytes()).hexdigest()},
 'scope':'Fresh Euler endpoint and physical-conversion audit. The practical tail consumes the separately proved gauge lemma at this endpoint and has no spatial-source or Gram-weight premise.'}
p=OUT/'independent_tail_conversion.json';p.write_text(json.dumps(out,indent=2)+'\n')
print('PASS independent Euler tail and exact physical conversion at',str(A))
print('Fresh four walls, winding eta>0.49, Euler gates and tail derivative gates all PASS')
print('Euler mass <',mass,'; |J| >',j,'; u^2+u_x^2 >',jet,'>',jet_admission)
print('receipt',p)
