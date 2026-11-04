#!/usr/bin/env python3
"""Independent 256-bit Euler reconstruction: complete coefficients and convex quadrature.

The primary certificate uses prefix sums and an erfi primitive.  This checker
instead groups by represented integer m, evaluates its complete signed divisor
coefficient, and encloses each complement integral by midpoint/trapezoid sums.
No primary head, correction or complement value is an arithmetic input.
"""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction
from time import monotonic
import argparse, hashlib, json, math
from flint import arb, ctx

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output', type=Path, required=True)
ap.add_argument('--panels', type=int, default=512)
args = ap.parse_args()
ctx.prec = 256
outdir = args.output.resolve()
primary_path = outdir/'euler.json'
primary = json.loads(primary_path.read_text())
A, B, H, K, D = Fraction(156821, 1000000), Fraction(1, 5), 2400000, 2391233, 30030
K0, panels = K-D, args.panels
assert panels >= 512
assert primary['a'] == [A.numerator, A.denominator]
assert primary['upper_time_rational'] == [1, 5]
assert primary['tail_start_index'] == H and primary['prefix_count'] == K
assert primary['mass_cap'] == '491/500'
a, b, cap = arb(A.numerator)/A.denominator, arb(1)/5, arb(491)/500
U, eps = arb(H).log(), arb(1)/H**2
sigma = arb(1)/2 + a*(U/2-eps)
logK0 = arb(K0).log()
kappa = a*logK0/2
primes = (2, 3, 5, 7, 11, 13)
divisors = [(1, 1, arb(0), arb(0))]
for p in primes:
    lp = arb(p).log()
    divisors += [(d*p, -mu, q+lp*lp/4, ld+lp) for d,mu,q,ld in list(divisors)]
assert len(divisors) == 64 and len({d for d,_,_,_ in divisors}) == 64
complete_divisors = {g: [(mu,q,ld) for d,mu,q,ld in divisors if g%d == 0]
                     for g,_,_,_ in divisors}
head, correction = arb(0), arb(0)
started = monotonic()
positive_terms = 0
for m in range(2, K+1):
    # A single selected prime has exactly zero complete coefficient.
    if m in primes:
        continue
    lm = arb(m).log()
    term = sum((mu*(a*(q+(lm-ld)*(lm-ld)/4)-sigma*lm).exp()
                for mu,q,ld in complete_divisors[math.gcd(m,D)]), arb(0))
    assert term > 0, (m, str(term))
    head += term
    positive_terms += 1
    if m < K0:
        multiplier = a*(logK0-lm)/2
        assert multiplier > 0
        correction += multiplier*term
    if m % 500000 == 0:
        print('independent represented products', m, 'seconds', round(monotonic()-started, 2), flush=True)
assert positive_terms == K-7
assert arb(primary['head']).contains(head)
assert arb(primary['head_correction']).contains(correction)

# f''(v)=[a/2+(a*v/2-(sigma-1))^2] f(v)>0.  The midpoint sum
# is below the integral and the trapezoid sum is above it on every panel.
lower_integral, upper_integral = arb(0), arb(0)
qB = sigma-1
def density(v):
    return (a*v*v/4-qB*v).exp()
for d,mu,q,ld in divisors:
    lo = arb(K//d).log()
    width = (U-lo)/panels
    assert width > 0
    midpoint = arb(0)
    trapezoid = (density(lo)+density(U))/2
    for j in range(panels):
        midpoint += density(lo+(arb(2*j+1)/2)*width)
        if j:
            trapezoid += density(lo+j*width)
    prefactor = (a*q-sigma*ld).exp()
    lower_integral += prefactor*width*midpoint
    upper_integral += prefactor*width*trapezoid
assert lower_integral < arb(primary['complement_exact_integral']) < upper_integral

# Independent positive Euler-product evaluation of the forcing.
forcing = (-a*U*U/4+U/2+a*eps*U).exp()
for p in primes:
    lp = arb(p).log()
    forcing *= 1+(a*lp*lp/4-sigma*lp).exp()
assert arb(primary['forcing']).contains(forcing)
corner_upper = head+upper_integral
equilibrium = (forcing+correction)/kappa
assert corner_upper < cap and equilibrium < cap
assert arb(primary['equilibrium']).contains(equilibrium)
def enc(v):
    return v.str(100, more=True)
out = {
    'status': 'PASS_INDEPENDENT_COMPLETE_EULER_RECONSTRUCTION_AND_CONVEX_QUADRATURE',
    'heat': str(A), 'upper_heat': str(B), 'precision_bits': ctx.prec,
    'tail_start_index': H, 'prefix_count': K, 'correction_cutoff': K0,
    'divisor_count': 64, 'positive_complete_terms': positive_terms,
    'algebraic_zero_terms': list(primes), 'panels_per_divisor': panels,
    'complete_head': enc(head), 'complete_head_correction': enc(correction),
    'complement_midpoint_lower': enc(lower_integral),
    'complement_trapezoid_upper': enc(upper_integral),
    'complement_bracket_width': enc(upper_integral-lower_integral),
    'independent_forcing_product': enc(forcing),
    'independent_corner_upper': enc(corner_upper),
    'independent_equilibrium': enc(equilibrium), 'mass_cap': '491/500',
    'all_complete_head_coefficients_strictly_positive_except_six_algebraic_zeros': True,
    'primary_head_and_correction_contain_independent_sums': True,
    'primary_erfi_complement_between_independent_convex_quadrature_bounds': True,
    'primary_receipt_sha256': hashlib.sha256(primary_path.read_bytes()).hexdigest(),
    'elapsed_seconds': monotonic()-started,
    'scope': 'Independent full finite Euler arithmetic. The continuum barrier, heat comparison and physical-gauge lemmas remain explicit analytic premises.'
}
path = outdir/'independent_full_euler_reconstruction.json'
path.write_text(json.dumps(out, indent=2)+'\n')
print('PASS independent complete Euler reconstruction', positive_terms, 'positive terms and', 64*panels, 'convex panels', flush=True)
print('corner upper', corner_upper, '<', cap, '; equilibrium', equilibrium, flush=True)
print('receipt', path, flush=True)
