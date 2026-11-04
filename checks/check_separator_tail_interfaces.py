#!/usr/bin/env python3
"""Independent targeted checks of the separator/tail analytical interfaces.

This is not a replacement for the full certificate replay. It independently
computes the analytic error budget, compares a direct complete Dirichlet sum
against an explicitly expanded moment polynomial at three exact points, and
checks a stronger rational physical-jet conversion. The saved moment bank is
a declared input; no claim of rebuilding all moments is made here.
"""
import argparse
import hashlib
import json
import math
import sys
import time
from fractions import Fraction as F
from pathlib import Path

import flint
from flint import acb, arb, ctx

if not __debug__ or sys.flags.optimize:
    raise SystemExit("Assertions must be enabled")

ctx.prec = 256
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--core", type=Path, help="Core root containing certificates/main/separator/moments_acb_256.json")
parser.add_argument("--moments", type=Path, help="Explicit moment bank path, overriding --core (e.g. a fresh replay)")
parser.add_argument("--output", required=True, type=Path)
args = parser.parse_args()
if args.core is None and args.moments is None:
    parser.error("Supply --core or --moments")
args.output.mkdir(parents=True, exist_ok=True)
started = time.monotonic()


def q(value):
    value = F(value)
    return arb(value.numerator) / value.denominator


def interval(left, right):
    left, right = F(left), F(right)
    return arb(str((left + right) / 2), str((right - left) / 2))


def enc(value):
    return value.str(85, more=True)


def alpha(value):
    return 1 / (2 * value) + 1 / (value - 1) + (value / (2 * arb.pi())).log() / 2


X, N, H, W, D = 6000000185827, 690988, 2400000, 72382294738709, 30030
T, a = F(1, 5), F(156821, 1000000)
n0 = arb(N) / 2
ell = n0.log()
Q = arb(X) / (4 * arb.pi())
L = Q.log()

# Whole-domain analytic admissions, derived directly from the displayed proof.
tball, yball = interval(0, T), interval(0, 1)
sball = acb((1 - yball) / 2, arb(X) / 2)
hball = 1 - sball
za = acb(yball / 2, q(F(-1, 4))) + tball * (ell - alpha(sball.conjugate())) / 2
zb = acb(-yball / 2, q(F(-1, 4))) + tball * (ell - alpha(hball)) / 2
assert abs(za) < q(F(2, 3)) and abs(zb) < q(F(2, 3))
assert alpha(hball).real / 2 > ell / 4
assert alpha(sball.conjugate()).real / 2 > ell / 4
assert Q - N * N > 427919
assert (N + 1)**2 - Q - q(T) / 16 > 954057
assert L / 2 > q(F(1, 50))

U, V = 2 * ell / 3, q(T) * ell * ell / 4
taylor_each = (U + V).exp() * (U**62 + V**62) / math.factorial(62)
ET = arb(N) * (1 + n0.sqrt()) * taylor_each
ET_sharper = 2 * arb(N).sqrt() * (1 + n0.sqrt()) * taylor_each
delta = q(T) * (1 + arb(8) / X**2) / (2 * arb(X)**2)
k = q(T) / (2 * (arb(X) - 6))
err_exp = (q(T)**2 * L**2 / 16 + q(F(313, 500))) / (arb(X) - q(F(333, 50)))
EAB = 2 * arb(N).sqrt() * (1 + (q(F(1, 50)) + k * arb(N).log()).exp())
EAB *= (delta * arb(N).log()).exp() * err_exp.expm1()
EC = (-L / 4).exp() * (
    q(F(124, 25)) / (arb(N) - q(F(1, 8)))
    + (3 * (L**2 + (arb.pi() / 2)**2).sqrt() + q(F(261, 25))) / (arb(X) - 12)
).exp()
total = ET + EAB + EC
assert ET < q(F("9.811176e-13"))
assert EAB < q(F("1.362431e-9"))
assert EC < q(F("0.001203005928212"))
assert total < q(F("0.001203007291623")) < q(F(1, 800))
assert q(F(1, 100)) - total > q(F(7, 800))

# The comparison uses the bank as a declared input. A complete fresh rebuild
# is a separate root-level replay, not asserted by this script.
bank_path = args.moments or (args.core / "certificates/main/separator/moments_acb_256.json")
bank = json.loads(bank_path.read_text())
assert bank["X"] == X and bank["N"] == N and bank["precision_bits"] == 256
assert [row["k"] for row in bank["moments"]] == list(range(184))
moments = [acb(arb(row["real"]), arb(row["imag"])) for row in bank["moments"]]
denominators = [[math.factorial(e) * math.factorial(j) * 4**j for j in range(62)] for e in range(62)]


def expanded_poly(z, t):
    zp, tp = [acb(1)], [arb(1)]
    for degree in range(61):
        zp.append(zp[-1] * z)
        tp.append(tp[-1] * t)
    result = acb(0)
    for e in range(62):
        for j in range(62):
            result += moments[e + 2*j] * zp[e] * tp[j] / denominators[e][j]
    return result


point_results = []
for time_exact, height_exact in ((F(0), F(0)), (T, F(1)), (F(345, 2048), F(23, 100))):
    tt, yy = q(time_exact), q(height_exact)
    s = acb((1-yy)/2, arb(X)/2)
    h = 1-s
    ah, ass = alpha(h), alpha(s)
    gamma = (-(s-h)*(arb.pi().log()+1)/2
             +(s/2-q(F(1, 2)))*(s/2).log()
             -(h/2-q(F(1, 2)))*(h/2).log()
             +tt*(ass**2-ah**2)/4).exp()
    beta = acb(-yy/2, q(F(-1, 4))) - tt*ah/2
    aa = acb(yy/2, q(F(-1, 4))) - tt*alpha(s.conjugate())/2
    polynomial = ((beta+tt*ell/4)*ell).exp()*expanded_poly(beta+tt*ell/2, tt)
    polynomial += gamma * (((aa+tt*ell/4)*ell).exp()*expanded_poly(aa+tt*ell/2, tt)).conjugate()
    wh, ws = h+tt*ah/2, s+tt*ass/2
    direct_h, direct_s = acb(0), acb(0)
    for n in range(1, N+1):
        ln = arb(n).log()
        heat = tt*ln*ln/4
        direct_h += (heat-wh*ln).exp()
        direct_s += (heat-ws*ln).exp()
    direct = direct_h+gamma*direct_s
    difference = abs(direct-polynomial)
    assert difference < ET_sharper
    point_results.append({"t": str(time_exact), "y": str(height_exact),
                          "complete_direct_Dirichlet_modulus": enc(abs(direct)),
                          "difference_upper": enc(difference.upper()),
                          "sharper_Taylor_envelope": enc(ET_sharper)})
    print("PASS direct full Dirichlet / expanded moment comparison", str(time_exact), str(height_exact), flush=True)

# Exact tail conversion, independently assembled from the real two-coordinate map.
mass, v0, d0 = F(491, 500), F(101, 10**8), F(71, 10**7)
Y = F(H)**2
eps_star = 2*T*(1/(4*Y)+1/Y**3)
inflation = mass*(eps_star+eps_star**2/2)
D2 = (F(19, 20)*v0)**2 + (F(2, 27)*(F(3, 5)*v0+F(19, 10)*d0))**2
assert D2 == F(234549697, 116640000000000000000)
debit = F(1, 500000)
assert 0 < inflation < debit and D2 < (debit-inflation)**2
j0 = 1-mass-debit
assert j0 == F(8999, 500000)
frob = F(19, 20)**2 + (F(2, 27)*F(3, 5))**2 + (F(2, 27)*F(19, 10))**2
assert frob == F(269521, 291600)
improved = j0*j0/frob
assert improved == F(59035878729, 168450625000000) > F(7, 20000)

# Independent directed seam and factor calculations, without reading Euler receipts.
U0, eps0 = arb(H).log(), arb(1)/H**2
sigma0 = q(F(1, 2))+q(a)*(U0/2-eps0)
qps = [(q(a)*arb(p).log()**2/4-sigma0*arb(p).log()).exp() for p in (2,3,5,7,11,13)]
rho_lo, rho_hi, L1, Ep = arb(1), arb(1), arb(0), arb(0)
for p, qp in zip((2,3,5,7,11,13), qps):
    assert 0 < qp < 1
    rho_lo *= 1-qp
    rho_hi *= 1+qp
    L1 += qp*arb(p).log()/(1-qp)
    Ep += qp*arb(p).log()/(1+qp)
c0, e0 = F(500000000001, 10**12), F(1, 10**24)
Ep *= q(c0)*rho_hi
length = (2*U0-eps0-4*q(c0)*L1)/(1+2*q(e0))
assert rho_lo > q(F(23,50)) and rho_hi < q(F(19,10))
assert Ep < q(F(3,5)) and L1 < q(F(9,10))
assert length > 27 and length > arb(D*H).log()
lower_wall_gap = arb(W)-4*arb.pi()*(arb(H)**2-q(a)/16)
upper_wall_gap = 4*arb.pi()*(arb(H+1)**2-q(T)/16)-W
assert lower_wall_gap > 0 and upper_wall_gap > 0
assert W-1 < 4*arb.pi()*H**2 < W
legacy_error = q(F("4.210432778383672e-7"))*arb(2).sqrt()
assert legacy_error < q(F("5.96e-7"))

out = {"status": "PASS_TARGETED_INDEPENDENT_INTERFACE_CHECKS",
       "python_flint": flint.__version__, "FLINT": flint.__FLINT_VERSION__, "precision_bits": ctx.prec,
       "separator": {"domain": ["0<=t<=1/5", "0<=y<=1", "x=6000000185827"],
                     "E_T": enc(ET), "E_T_using_2sqrtN": enc(ET_sharper),
                     "E_AB": enc(EAB), "E_C": enc(EC), "total": enc(total),
                     "physical_reserve_from_rational_1_100_floor": enc(q(F(1,100))-total),
                     "legacy_component_radius_corrected_budget": enc(legacy_error),
                     "moments_bank_sha256": hashlib.sha256(bank_path.read_bytes()).hexdigest(),
                     "direct_sum_crosschecks": point_results},
       "tail": {"squared_error": str(D2), "inflation_bound": str(inflation),
                "resultant_lower": str(j0), "Frobenius_squared_cap": str(frob),
                "improved_jet_squared_lower": str(improved), "rational_admission": "7/20000",
                "rho_lower": enc(rho_lo), "rho_upper": enc(rho_hi), "Eprime_upper": enc(Ep),
                "L1": enc(L1), "phase_length_lower": enc(length),
                "W_minus_H_wall_at_a": enc(lower_wall_gap), "next_wall_at_b_minus_W": enc(upper_wall_gap)},
       "elapsed_seconds": time.monotonic()-started,
       "scope": "Fresh error, phase, seam and rational reserve checks, plus three complete direct Dirichlet/model comparisons. The saved moment bank is an input and the whole cover is not replayed here. The tail consumes the separately proved balanced-gauge remainder theorem. No proof of the full Lambda bound is asserted by this script."}
dest = args.output / "interface_check_receipt.json"
dest.write_text(json.dumps(out, indent=2)+"\n")
print("PASS independent interfaces; improved conditional physical jet floor > 7/20000", flush=True)
print("receipt", dest, flush=True)
