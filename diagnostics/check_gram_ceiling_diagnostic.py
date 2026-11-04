#!/usr/bin/env python3
"""Direct Arb check of the v0.6 four-prime Gram-ceiling diagnostic.

Rebuilds P1, S and 2*P1-S from all 690988 exact source coefficients.
The feasibility comparison uses the positive root of the published Q
perturbation polynomial plus the first [C,C+7] entrant integral. It is
not a complete Gram certificate, a new Newman bound, or a limit applying
to different source supports, primes or analytic admission estimates.
"""
import argparse
import hashlib
import json
import platform
import sys
import time
from fractions import Fraction
from pathlib import Path

import flint
from flint import arb, ctx

if not __debug__ or sys.flags.optimize:
    raise SystemExit('Run with assertions enabled.')

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output', required=True, type=Path)
ap.add_argument('--bits', type=int, default=256)
args = ap.parse_args()
if args.bits < 192:
    raise SystemExit('At least 192 bits required.')
ctx.prec = args.bits
started = time.monotonic()


def q(value):
    value = Fraction(value)
    return arb(value.numerator) / value.denominator


def enc(value):
    return value.str(100, more=True)


C, X = 690988, 6000000185827
endpoint = Fraction(156821, 1000000)
root_left = Fraction('0.156820421521')
root_right = Fraction('0.156820421522')
t = q(endpoint)
tleft, tright = q(root_left), q(root_right)
tinterval = arb(q((root_left+root_right)/2), q((root_right-root_left)/2))
x = arb(X)
c = (1+x*x).log()/8 - (4*arb.pi()).log()/4 - 1/(2*(1+x*x))

smooth = [1]
for prime in (2,3,5,7):
    expanded = []
    for old in smooth:
        n = old
        while n <= C:
            expanded.append(n)
            n *= prime
    smooth = expanded
smooth = set(smooth)
assert len(smooth) == 1160

P, S, ceiling, left_ceiling, right_ceiling, derivative = [arb(0) for _ in range(6)]
for n in range(1,C+1):
    logn = arb(n).log()
    heat_exponent = logn*logn/4 - c*logn
    base = -logn/2
    coefficient = (t*heat_exponent + base).exp()
    S += coefficient
    sign = 1 if n in smooth else -1
    if sign == 1:
        P += coefficient
    ceiling += sign*coefficient
    left_ceiling += sign*(tleft*heat_exponent + base).exp()
    right_ceiling += sign*(tright*heat_exponent + base).exp()
    derivative += sign*heat_exponent*(tinterval*heat_exponent + base).exp()
    if n % 200000 == 0:
        print('DIRECT_SOURCE',n,'elapsed',round(time.monotonic()-started,3),flush=True)
assert ceiling.overlaps(2*P-S)

p = q(Fraction(101,200000000))
companion_error = q(Fraction(142,10000000)+Fraction(1,250000000000))
linear = 25*p + companion_error
constant = q(Fraction(81,2))*p + p*companion_error
mu_critical = (linear+(linear*linear+52*constant).sqrt())/26


def entrant(heat):
    B = q(Fraction(1,2))+heat*c-1
    root = heat.sqrt()
    factor = arb.pi().sqrt()/root * (-B*B/heat).exp()
    low = (heat*arb(C).log()/2-B)/root
    high = (heat*arb(C+7).log()/2-B)/root
    return factor*(high.erfi()-low.erfi())


I = entrant(t)
required = mu_critical + I
headroom_percent = 100*(ceiling/required-1)
left_test = left_ceiling-entrant(tleft)-mu_critical
right_test = right_ceiling-entrant(tright)-mu_critical
assert I > 0
assert mu_critical < q(Fraction(1,790))
assert ceiling > q(Fraction(4,3125))
assert left_test < 0 < right_test
assert derivative > 0
# Throughout this bracket the entrant integrand has negative time derivative.
# Consequently the derivative of ceiling - entrant - mu_critical is positive.
assert arb(C+7).log() < 4*c

rounded_checks = {}
for name, value, printed in [
    ('P1',P,'2.325239274751'),
    ('S',S,'4.649173031326'),
    ('ceiling',ceiling,'0.001305518176'),
    ('required_ceiling',required,'0.001262364858'),
]:
    tolerance = q(Fraction(1,2*10**12))
    assert abs(value-q(printed)) < tolerance
    rounded_checks[name] = printed
assert q('3.35') < headroom_percent < q('3.45')

result = {
    'status':'PASS_DIRECT_ARB_GRAM_CEILING_AND_FEASIBILITY_DIAGNOSTIC',
    'precision_bits':ctx.prec, 'python':platform.python_version(),
    'python_flint':flint.__version__, 'FLINT':flint.__FLINT_VERSION__,
    'checker_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    'X':X, 'C':C, 'smooth_primes':[2,3,5,7], 'smooth_count':len(smooth),
    'heat':str(endpoint), 'synthetic_amplitude':'4/3125',
    'P1':enc(P), 'S':enc(S), 'ceiling_direct_signed_sum':enc(ceiling),
    'ceiling_formula_check':enc(2*P-S),
    'Hermitian_Q_positive_root':enc(mu_critical),
    'first_leaf':[C,C+7], 'entrant_integral':enc(I),
    'required_ceiling_using_Q_root':enc(required),
    'relative_headroom_percent':enc(headroom_percent),
    'printed_rounding_checks':rounded_checks,
    'feasibility_comparison_definition':'F(t)=2*P1(t)-S(t)-I_[C,C+7](t)-positive_root(Q)',
    'feasibility_root_bracket':[str(root_left),str(root_right)],
    'left_F_strictly_negative':enc(left_test),
    'right_F_strictly_positive':enc(right_test),
    'ceiling_derivative_on_bracket':enc(derivative),
    'entrant_time_derivative_strictly_negative':True,
    'scope':__doc__,
    'interpretation':'The signed endpoints and monotonicity certify a unique root of this scalar diagnostic in the stated bracket. This comparison permits changing delta and uses this specific first-leaf debit and sufficient Hermitian Q budget. It does not certify a lower endpoint or establish a universal obstruction to other transfer estimates.',
    'elapsed_seconds':time.monotonic()-started,
}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
