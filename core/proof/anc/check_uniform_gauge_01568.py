#!/usr/bin/env python3
"""Exact-rational gates for a uniform balanced gauge from 98/625 to 1/5.

The accompanying analytic proof derives every inequality reduced here. No
stored arrays, receipts, binary floats or transcendental library are used.
The finite centred-moment premise is certified by the separate Arb script.
"""
from fractions import Fraction as F
from pathlib import Path
import argparse
import json
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit('Assertions must be enabled for certification.')
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output',type=Path,default=Path(__file__).with_name('UNIFORM_GAUGE_01568_RECEIPT.json'))
args=ap.parse_args()
X=6000000185827
U=X-1
U0=6000000000000
W=120000000000000
a,T=F(98,625),F(1,5)
h0,eps=F(1,100000),F(1,10**12)
Llo,Lhi=F(2689,100),F(27)
p_floor=F(51,50)
complete_mass_cap=1+1/(p_floor-1)
gates={}

def gate(name,condition):
    if not condition:raise ArithmeticError('FAIL '+name)
    gates[name]=True

def rec(q):
    q=F(q)
    return {'numerator':str(q.numerator),'denominator':str(q.denominator)}

def exp_bracket(x,n=128):
    x=F(x)
    if not 0<=x<n+2:raise ValueError('Exponential enclosure domain')
    term=total=F(1)
    for j in range(1,n+1):
        term*=x/j
        total+=term
    first=term*x/(n+1)
    return total,total+first/(1-x/(n+2))

gate('U_above_6e12',U>U0)
gate('L_U_above_26_89',exp_bracket(Llo)[1]<F(7*U,88))
gate('L_U_below_27',F(U,12)<exp_bracket(27)[0])
gate('log_X_below_30',X<exp_bracket(30)[0])
gate('log_W_below_33',W<exp_bracket(33)[0])
gate('L_W_below_30',F(W,12)<exp_bracket(30)[0])
gate('Cauchy_radius_below_half',12/Llo<F(1,2))
qlo=F(U0,16)
delta=T*(F(1,U0**2)+F(8,U0**4))/2
p_lower=F(1,2)+a*(Llo/8-h0/4)-delta
Zcap=T*T*Lhi*Lhi/16+F(313,500)
Acap=420*Zcap/U0
gate('complete_saddle_exponent_above_51_50',p_lower>p_floor)
gate('natural_index_log_allowance',T/(32*qlo)<h0)
gate('natural_index_squared_below_v',F(U0,12)+T/16<U0)
gate('q_plus_T16_below_q_squared',qlo+T/16<qlo*qlo)
gate('AB_exponent_below_half',Zcap/(U0-F(333,50))<F(1,2))
gate('AB_denominator_above_v_half',U0-F(333,50)>F(U0,2))
ratio_log_cap=F(1,100)+h0/2+T*30/(8*(U0-6))
gate('second_chirality_ratio_log_below_011',ratio_log_cap<F(11,1000))
ABfactor=4*complete_mass_cap*(1+F(1000,989))
gate('complete_AB_factor_below_412',ABfactor<412)
gate('sqrt_q_above_600000',qlo>600000**2)
gate('left_crossing_log_allowance',600000*(h0-h0*h0/2)>2)
gate('right_crossing_log_allowance',600000*h0>2)
gate('crossed_index_below_sqrt_v',F(1,3)+F(2,600000)<1)
gate('crossing_delta_log_below_001',delta*30/2<F(1,1000))
crossing_exponent=3*h0/4+T*h0*h0/4+F(1,1000)
crossing_factor=(1+1/(1-F(11,1000)))/(1-crossing_exponent)
gate('both_crossed_chiralities_below_21_10',crossing_factor<F(21,10))
Jcap=F(93,25)/(600000-F(9,8))+(3*28+F(261,25))/(U0-12)
Cfactor=F(100001,100000)
gate('C_correction_below_1e_5',Jcap<F(1,100000))
gate('C_exponential_below_100001_100000',1/(1-Jcap)<Cfactor)
gate('two_sided_prefactor_constant',T/2+(2*T+5)/U0<1)
rhocap=(T*Lhi/4+1)/(U0-6)
gate('rho_below_1e_12',rhocap<F(1,10**12))
gate('balanced_small_exponential',1/(1-rhocap/4)<F(1001,1000))
gate('balanced_large_exponential',exp_bracket(3+F(1,U0))[1]<21)
gate('log_centre_allowance',F(1,U0)<eps)
gate('LA_decreases',1/(Llo+eps)+2/Llo<1)
gate('Lg_decreases',1/(Llo+eps)<F(1,4)+a*Llo/8)
gcap=F(100693,10**11)
gaussian_exponent=Llo/4+a*Llo*Llo/16
gate('gaussian_cap',exp_bracket(gaussian_exponent)[0]>1/gcap)
Vderived=Acap+Cfactor*gcap
Dderived=(Lhi+eps)*F(1001,1000)*(21*Acap+(Cfactor+F(21,10))*gcap)/12
Vcap,Dcap=F(101,10**8),F(71,10**7)
gate('value_error_below_101e_8',Vderived<Vcap)
gate('derivative_error_below_71e_7',Dderived<Dcap)
beta_derived=T*(F(30**2+4,8))*(F(1,U0)+F(7,U0**2)+F(4,U0**3))
betacap=F(1,250000000000)
gate('companion_error_below_4e_12',beta_derived<betacap)
gate('positive_phase_correction',3*a*U0/4>7*a/2+F(3,2))
ellcap=30+F(1,2*U0**2)+T*((15+F(1,4*U0**2))*F(7,U0**2)+F(1,U0)+F(4,U0**3))
gate('finite_ell_below_31',ellcap<31)
gate('natural_gap_above_13',Llo/2-h0>13)
gate('log32_above_3',exp_bracket(3)[1]<32)
gate('log32_below_7_2',32<exp_bracket(F(7,2))[0])
gate('centred_phase_positive',Llo-7>0)
gate('centred_phase_upper_below_25',ellcap-6<25)

# The following implication consumes the separately certified centred moment
# M_32 < 81/4. It does not claim that this rational program proves that premise.
p_error,q_error=Vcap/2,2*Dcap+betacap
Mcentre=F(81,4)
r0=F(1,790)
Q=13*r0*r0-(25*p_error+q_error)*r0-2*Mcentre*p_error-p_error*q_error
Qprime=26*r0-(25*p_error+q_error)
gate('admission_1_790_reserve_above_3e_7',Q>F(3,10**7))
gate('admission_derivative_positive',Qprime>0)
gate('tail_value_cap_is_dominated',Vcap<F(1,400000))
gate('tail_derivative_cap_is_dominated',Dcap<F(1,50000))

out={
 'status':'PASS_UNIFORM_GAUGE_01568_AND_CONDITIONAL_CENTRED_ADMISSION',
 'heat_interval':[str(a),str(T)],'X':X,'finite_exterior_W_cap':W,
 'all_height_value_error_cap':str(Vcap),'all_height_derivative_error_cap':str(Dcap),
 'all_height_companion_error_cap':str(betacap),
 'finite_centred_moment_premise':str(Mcentre),'centering_logarithm_of_integer':32,
 'finite_admission_model_floor':str(r0),
 'gates':gates,
 'rational_bounds':{n:rec(v) for n,v in {
  'p_lower':p_lower,'p_floor':p_floor,'complete_mass_cap':complete_mass_cap,
  'AB_factor':ABfactor,'C_correction_cap':Jcap,'C_exponential_cap':Cfactor,
  'A_cap':Acap,'gaussian_exponent':gaussian_exponent,'g_cap':gcap,
  'value_derived_upper':Vderived,'value_cap':Vcap,
  'derivative_derived_upper':Dderived,'derivative_cap':Dcap,
  'companion_derived_upper':beta_derived,'companion_cap':betacap,
  'ell_upper':ellcap,'p_error':p_error,'q_error':q_error,
  'admission_reserve':Q,'admission_derivative':Qprime}.items()},
 'scope':'Exact arithmetic for the accompanying uniform analytic proof. The all-height gauge is unconditional given the published approximation theorem. Admission additionally consumes the separate complete finite centred-moment certificate and stable-model premise. No global Newman bound is asserted by this file.'}
args.output.parent.mkdir(parents=True,exist_ok=True)
args.output.write_text(json.dumps(out,indent=2)+'\n')
print('PASS',len(gates),'exact-rational gates')
print('Gauge domain: 98/625 <= t <= 1/5, x >=',X)
print('Value <',Vcap,'; derivative <',Dcap,'; companion <',betacap)
print('Centred-moment admission 1/790 reserve:',Q)
print('Receipt:',args.output)
