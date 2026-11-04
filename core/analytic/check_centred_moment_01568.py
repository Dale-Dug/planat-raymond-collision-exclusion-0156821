#!/usr/bin/env python3
"""Fresh complete centred first-moment bounds on closed index leaves.

No stored arrays/receipts or quadrature are used. Exact finite prefix and an
erfi antiderivative are evaluated in Arb. See the supplied analytic proof.
"""
from pathlib import Path
from fractions import Fraction as F
import argparse
import json
import sys
from flint import arb,ctx

if not __debug__ or sys.flags.optimize:
    raise SystemExit('Assertions must be enabled for certification.')
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output',type=Path,default=Path(__file__).with_name('CENTRED_MOMENT_01568_RECEIPT.json'))
ap.add_argument('--bits',type=int,default=192)
args=ap.parse_args()
if args.bits<192:raise ValueError('At least 192 bits required')
ctx.prec=args.bits
X_INT,W_INT,H_INT,C_INT=6000000185827,120000000000000,3100000,690988
X,W,H=map(arb,(X_INT,W_INT,H_INT))
a,T=arb(98)/625,arb(1)/5
a_exact,T_exact=F(98,625),F(1,5)
K=128
centre=arb(32).log()
uK=arb(K).log()
Mcap=arb(81)/4
gates={}

def enc(v):return v.str(90,more=True)
def gate(name,condition):
    if not condition:raise ArithmeticError('FAIL '+name)
    gates[name]=True

def coefficient_c(x):
    return ((1+x*x).sqrt()/(4*arb.pi())).log()/4-1/(2*(1+x*x))

gate('positive_heat_band',F(0)<a_exact<T_exact<F(1,2))
gate('finite_natural_index_upper_wall',(H+1)**2-W/(4*arb.pi())-T/16>0)
gate('finite_natural_index_lower_wall',X/(4*arb.pi())+a/16-C_INT**2>0)
gate('prefix_above_centre',K>32)
gate('centre_log_between_3_and_7_2',centre>3 and centre<arb(7)/2)
ends=[C_INT]
while ends[-1]<H_INT:
    ends.append(min(H_INT,ends[-1]*101//100))
gate('cover_starts_at_C',ends[0]==C_INT)
gate('cover_ends_at_H',ends[-1]==H_INT)
gate('cover_strictly_increasing',all(l<u for l,u in zip(ends,ends[1:])))
leaves=[]
for index,(L,U) in enumerate(zip(ends,ends[1:]),1):
    xleft=X if L==C_INT else 4*arb.pi()*(arb(L)**2-T/16)
    cleft=coefficient_c(xleft)
    sigma=arb(1)/2+a*cleft
    B=sigma-1
    uU=arb(U).log()
    gK=1+(uK-centre)*(a*uK/2-sigma)
    gU=1+(uU-centre)*(a*uU/2-sigma)
    prefix=f'leaf_{index:03d}_'
    gate(prefix+'position_not_left_of_X',xleft>=X)
    gate(prefix+'all_coefficient_heat_exponents_nonpositive',uU<4*cleft)
    gate(prefix+'convex_derivative_at_prefix_negative',gK<0)
    gate(prefix+'convex_derivative_at_upper_negative',gU<0)
    head=arb(0)
    for n in range(1,K+1):
        u=arb(n).log()
        distance=(arb(32)/n).log() if n<32 else (arb(n)/32).log()
        head+=distance*(a*u*u/4-sigma*u).exp()
    factor=(arb.pi()/a).sqrt()*(-B*B/a).exp()
    I=factor*(((a*uU/2-B)/a.sqrt()).erfi()-((a*uK/2-B)/a.sqrt()).erfi())
    J=2/a*((a*uU*uU/4-B*uU).exp()-(a*uK*uK/4-B*uK).exp()+B*I)
    tail=J-centre*I
    upper=head+tail
    gate(prefix+'tail_integrals_positive',I>0 and tail>0)
    gate(prefix+'complete_centred_moment_below_81_4',upper<Mcap)
    leaves.append({'left_index':L,'right_index':U,'position_lower':enc(xleft),
      'sigma_lower':enc(sigma),'derivative_quadratic_at_log128':enc(gK),
      'derivative_quadratic_at_log_upper':enc(gU),'exact_prefix_upper':enc(head),
      'density_integral':enc(I),'centred_tail_integral':enc(tail),
      'complete_centred_moment_upper':enc(upper)})
max_ball=max((arb(z['complete_centred_moment_upper']) for z in leaves),key=lambda z:z.mid())
out={'status':'PASS_UNIFORM_CENTRED_FIRST_MOMENT_01568','heat_interval':['98/625','1/5'],
 'X':X_INT,'W_cap':W_INT,'C':C_INT,'H_cap':H_INT,'bits':args.bits,
 'centering_logarithm_of_integer':32,'exact_prefix_endpoint':K,
 'uniform_centred_moment_cap':'81/4','maximum_leaf_upper':enc(max_ball),
 'closed_leaf_count':len(leaves),'closed_index_endpoints':ends,
 'gates':gates,'leaves':leaves,
 'scope':'Uniform bound for the complete right-natural-index sum of a_n(t,x)*abs(log(n/32)). Finite prefix plus exact erfi integral on all closed leaves; all coefficients are majorised from the lower heat and left spatial wall. This is an analytic-premise certificate, not a source Gram certificate or global Newman bound.'}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(out,indent=2)+'\n')
print('PASS',len(gates),'fresh Arb gates;',len(leaves),'closed moment leaves')
print('Uniform centred moment < 81/4, maximum leaf upper:',enc(max_ball))
print('Domain: 98/625 <= t <= 1/5, X <= x <= 120000000000000')
print('Receipt:',args.output)
