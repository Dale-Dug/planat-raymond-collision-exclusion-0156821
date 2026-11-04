#!/usr/bin/env python3
"""Fresh Arb Euler-13 head/complement barrier, exact-input reconstruction.

Uses an erfi antiderivative for the complement, independently of the
original 512-panel convex quadrature. The complete signed divisor identity
is summed in Arb. Global physical conclusion needs the analytic positivity,
monotonicity, completed-resultant and balanced-gauge proofs.
"""
import sys
if not __debug__ or sys.flags.optimize:
 raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from time import monotonic
from fractions import Fraction as F
import argparse,json
import flint
from flint import arb,ctx
ap=argparse.ArgumentParser();ap.add_argument('--a-num',type=int,default=156821);ap.add_argument('--a-den',type=int,default=1000000)
ap.add_argument('--output',required=True,type=Path);ap.add_argument('--mass-cap')
ap.add_argument('--start-index',type=int,default=2400000)
ap.add_argument('--prefix-count',type=int)
args=ap.parse_args();ctx.prec=192
OUT=args.output.resolve();OUT.mkdir(parents=True,exist_ok=True)
assert F(98,625)<=F(args.a_num,args.a_den)<=F(1,5), 'The supplied gauge caps are certified only for a >= 98/625'
H=args.start_index;K=args.prefix_count or (H-8767);D=30030;cut=K-D
assert H>=2299999 and D<K<H
a=arb(args.a_num)/args.a_den;b=arb(1)/5;eps=arb(1)/H**2
U=arb(H).log();sigma=arb(1)/2+a*(U/2-eps);kappa=a*arb(cut).log()/2
divisors=[(1,1,arb(0))]
for p in (2,3,5,7,11,13):
    term=arb(p).log()**2/4
    divisors += [(d*p,-mu,Q+term) for d,mu,Q in list(divisors)]
assert len(divisors)==64 and len({d for d,_,_ in divisors})==64
need={K//d for d,_,_ in divisors}|{cut//d for d,_,_ in divisors}
prefix={};s0=arb(0);s1=arb(0);start=monotonic()
for n in range(1,K+1):
    l=arb(n).log();f=(a*l*l/4-sigma*l).exp()
    s0+=f;s1+=l*f
    if n in need:prefix[n]=(s0,s1)
    if n%500000==0:print('prefix',n,'elapsed',round(monotonic()-start,1),flush=True)
head=arb(-1);correction=-kappa;complement=arb(0);bsum=arb(0)
root=a.sqrt();B=sigma-1
factor=arb.pi().sqrt()/root*(-B*B/a).exp()
end=((a*U/2-B)/root).erfi()
for d,mu,Q in divisors:
    lg=arb(d).log();positive=(a*Q-sigma*lg).exp();signed=mu*positive
    head+=signed*prefix[K//d][0]
    P0,P1=prefix[cut//d]
    correction+=signed*((kappa-a*lg/2)*P0-a*P1/2)
    lower=arb(K//d).log()
    integral=factor*(end-((a*lower/2-B)/root).erfi())
    assert integral>0
    complement+=positive*integral
    bsum+=positive
forcing=(-a*U*U/4+U/2+a*eps*U).exp()*bsum
corner=head+complement;equilibrium=(forcing+correction)/kappa
assert head>0 and correction>0
print('FRESH_MASS_CORNER',corner,'EQUILIBRIUM',equilibrium,flush=True)
def asarb(q):return arb(q.numerator)/q.denominator
mass_cap=None
if args.mass_cap:
    mass_cap=F(args.mass_cap);assert 0<mass_cap<1
    assert corner<asarb(mass_cap) and equilibrium<asarb(mass_cap)
elif corner<1 and equilibrium<1:
    for denominator in (100,1000,10000):
        for numerator in range(1,denominator):
            trial=F(numerator,denominator)
            if corner<asarb(trial) and equilibrium<asarb(trial):
                mass_cap=trial;break
        if mass_cap is not None:break
print('RATIONAL_MASS_CAP',str(mass_cap),flush=True)
mins=(4,10,30,210,2310,30030)
def concave(n):
    v=arb(n).log();return v*(U/2-eps-v/4)
monotonicity=[]
for k,m in enumerate(mins,1):
    left=concave(m)-arb(k)/a;right=concave(K)-arb(k)/a
    assert left>0 and right>0
    monotonicity.append({'selected_prime_count':k,'minimum_nonzero_index':m,'left_margin':str(left),'right_margin':str(right)})
assert concave(6)>1/a
assert -a*U/2+arb(1)/2+a*eps<0
assert arb(D).log()/4<U/2-eps and U/4>eps
qps=[(a*arb(p).log()**2/4-sigma*arb(p).log()).exp() for p in (2,3,5,7,11,13)]
prodmin=arb(1);prodmax=arb(1);L1=arb(0);Emoment=arb(0)
for p,z in zip((2,3,5,7,11,13),qps):
    assert 0<z<1
    prodmin*=1-z;prodmax*=1+z;L1+=z*arb(p).log()/(1-z);Emoment+=z*arb(p).log()/(1+z)
cx=arb(500000000001)/10**12
Eprime=cx*prodmax*Emoment
ell0=(2*U-eps-4*cx*L1)/(1+arb(2)/10**24)
assert prodmin>arb(23)/50 and prodmax<arb(19)/10 and Eprime<arb(3)/5 and L1<arb(1)
assert ell0>27 and ell0>arb(D*H).log()
assert 4*arb.pi()*(H*H-b/16)>6000000185827
assert 3*a*H**2/4>7*b/2+arb(3)/2  # elementary sufficient gate for 4Theta_x>log(x/4pi)
E0=F(19,10);E1=F(3,5);v=F(101,10**8);der=F(71,10**7);P0=F(27);cap=F(1,500000)
D2=(E0*v/2)**2+(2*(E1*v+E0*der)/P0)**2
Y=F(H)**2;tb=F(1,5)
epsilon=2*tb*(F(1)/(4*Y)+F(1)/Y**3);infl=(mass_cap if mass_cap is not None else F(1))*(epsilon+epsilon*epsilon/2)
assert cap>infl and D2<(cap-infl)**2
j=(1-mass_cap-cap) if mass_cap is not None else F(0)
jet=j*j/(F(179,180)**2+F(19,135)**2)
jet_admission=None
if mass_cap is not None:
    assert j>0 and jet>0
    for jet_denominator in (10,100,1000,10000,100000,1000000,10**8,10**10,10**12,10**16,10**20):
        if jet>F(1,jet_denominator):jet_admission=F(1,jet_denominator);break
    assert jet_admission is not None
if F(args.a_num,args.a_den)==F(156821,1000000) and H==2400000 and mass_cap==F(491,500):
    assert jet>F(3,10000)
    jet_admission=F(3,10000)
out={"a":[args.a_num,args.a_den],"upper_time_rational":[1,5],"precision_bits":ctx.prec,"python_flint":flint.__version__,"tail_start_index":H,"prefix_count":K,"mass_cap":str(mass_cap) if mass_cap is not None else None,"monotonicity_gates":monotonicity,"qps":[str(z) for z in qps],"L1":str(L1),"divisor_count":64,"head":str(head),"head_correction":str(correction),"complement_exact_integral":str(complement),"forcing":str(forcing),"kappa":str(kappa),"corner":str(corner),"equilibrium":str(equilibrium),"ell0":str(ell0),"E_min":str(prodmin),"E_max":str(prodmax),"Eprime_max":str(Eprime),"physical_conversion":{"gauge_value_cap":str(v),"gauge_derivative_cap":str(der),"rational_remainder_squared":str(D2),"resultant_lower":str(j),"jet_squared_admission":str(jet_admission) if jet_admission is not None else None,"norm_inflation_upper":str(infl),"epsilon_upper":str(epsilon),"total_debit_cap":str(cap),"jet_squared_lower":str(jet),"status":"PASS conditional on uniform balanced remainder lemma" if mass_cap is not None else "FAIL_MASS_NOT_BELOW_ONE"},"analytic_endpoint_gates":"PASS","elapsed_seconds":monotonic()-start,"scope":"Fresh arithmetic certificate of Euler-13 mass barrier and endpoint inequalities; physical and positivity lemmas are separate analytical premises"}
dest=OUT/'euler.json';dest.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2),flush=True)

assert mass_cap is not None, 'The fresh mass barrier is not below one; no positive physical conversion claimed'
