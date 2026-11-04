#!/usr/bin/env python3
"""Exact rational audit of optional stronger admission and tail conversions.

This checks the arithmetic consequences of explicitly stated analytic
premises. It neither proves those premises nor certifies a new heat endpoint.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
gates = {}
def gate(name, value):
    if not value:
        raise ArithmeticError(name)
    gates[name] = True

eps0, eps1, epsB = F(101,10**8), F(71,10**7), F(1,250000000000)
p, q = eps0/2, 2*eps1+epsB
def Q(r):
    return 13*r*r-(25*p+q)*r-F(81,2)*p-p*q
def Qprime(r):
    return 26*r-(25*p+q)
gate('main_1_790_reserve_above_3e_7', Q(F(1,790)) > F(3,10**7))
gate('main_1_790_Q_monotone', Qprime(F(1,790)) > 0)
gate('optional_1_796_reserve_above_3e_8', Q(F(1,796)) > F(3,10**8))
gate('optional_1_796_Q_monotone', Qprime(F(1,796)) > 0)
gate('same_budget_does_not_admit_1_797', Q(F(1,797)) < 0)

# Rectangular real/imaginary radii, converted without approximating sqrt(2).
old_scalar_cap, corrected_scalar_cap = F(4211,10**10), F(596,10**9)
gate('sqrt2_scalar_correction', 2*old_scalar_cap**2 < corrected_scalar_cap**2)

# The physical resultant lower bound is a premise proved by the complete
# Euler argument. The Frobenius norm bounds the squared operator norm.
resultant = F(8999,500000)
frobenius_squared = F(19,20)**2+(F(2,27)*F(3,5))**2+(F(2,27)*F(19,10))**2
strong_jet = resultant**2/frobenius_squared
gate('Frobenius_fraction', frobenius_squared == F(269521,291600))
gate('physical_jet_fraction', strong_jet == F(59035878729,168450625000000))
gate('physical_jet_above_7_20000', strong_jet > F(7,20000))
gate('retains_original_3_10000_contract', strong_jet > F(3,10000))
gate('positive_finite_RH_margin', 2*3000175332800-6000000185827 == 350479773)

receipt = {
 'status': 'PASS_EXACT_ADDITIONAL_RESERVES',
 'gates': gates,
 'main_Hermitian_reserve': str(Q(F(1,790))),
 'optional_1_796_Hermitian_reserve': str(Q(F(1,796))),
 'failed_1_797_reserve_for_same_budget': str(Q(F(1,797))),
 'corrected_old_scalar_error_cap': str(corrected_scalar_cap),
 'squared_Frobenius_norm_cap': str(frobenius_squared),
 'stronger_physical_jet_floor': str(strong_jet),
 'scope': 'Exact consequences of the separately proved gauge, stability, moment and Euler premises. Optional bounds do not change the main certificate and imply no lower heat endpoint.'
}
args.output.parent.mkdir(parents=True, exist_ok=True)
args.output.write_text(json.dumps(receipt, indent=2)+'\n')
print(receipt['status'],len(gates),'exact checks')
