#!/usr/bin/env python3
"""Independent 256-bit Arb replay of all 56 ordinary recovery leaves.

Uses the supplied source-bank coefficient enclosures as inputs. It rebuilds
the synthetic weight from P1/M1 and evaluates the algebraically cancelled
formula R^2=delta^2*(1+sum B_k*(1-m_k^(-2s))/vstar), never importing a
stored recovery, h, q or entrant-integral value as a computational input.
The bank's coefficients still depend on the separate source reconstruction.
"""
from pathlib import Path
from fractions import Fraction
import argparse
import hashlib
import json
import sys
from flint import arb, ctx
import flint

assert __debug__ and not sys.flags.optimize
ctx.prec=256
HERE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--core',required=True,type=Path,
                help='Scientific input root containing transport/PROOF_INPUT_BINDINGS.json.')
ap.add_argument('--certificates',required=True,type=Path,
        help='Replay output root containing transport/source1/source_bank.json.')
ap.add_argument('--input-label',default='provided_source_bank',
                help='Human-readable provenance label; does not substitute for input hashes.')
ap.add_argument('--output',type=Path,default=HERE)
args=ap.parse_args()
CORE=args.core.resolve();CERT=args.certificates.resolve()
args.output.mkdir(parents=True,exist_ok=True)
def read(p):return json.loads(Path(p).read_text())
def q(x):
    x=Fraction(x)
    return arb(x.numerator)/x.denominator
def enc(x):return x.str(100,more=True)
def source_c(x):
    return (1+x*x).log()/8-(4*arb.pi()).log()/4-1/(2*(1+x*x))

cfg=read(CORE/'transport/PROOF_INPUT_BINDINGS.json')
a=q(cfg['heat']);b=q(cfg['upper_heat'])
C=cfg['old_support_cutoff'];X=cfg['X'];floor=q(cfg['finite_admission_floor'])
reports=[]
for i,spec in enumerate(cfg['sources'],1):
    base=CERT/f'transport/source{i}'
    bank=read(base/'source_bank.json');cover=read(base/'simple_spatial.json')
    delta=q(spec['delta']);theta=q(spec['mixing'])
    P=arb(bank['P1']);M=arb(bank['M1'])
    assert P>0 and M>0
    vstar=delta*(theta/(P*P)+(1-theta)/(M*M)).sqrt()
    assert vstar>0
    Y=arb(X) if i==1 else 4*arb.pi()*(spec['anchor_index']**2-b/16)
    bins=[(int(r),arb(v)) for k,r,v,count,total in bank['bins']]
    assert len(bins)==224 and all(v>0 for r,v in bins)
    leaves=[]
    for row in cover['leaves']:
        L,U=row['L'],row['U']
        x=arb(X) if L==C else 4*arb.pi()*(L*L-b/16)
        if (i==1 and L==C) or (i>1 and L==spec['anchor_index']):
            shift=arb(0)
        else:
            shift=a*((((1+x*x)/(1+Y*Y)).log()/8)
                     +1/(2*(1+Y*Y))-1/(2*(1+x*x)))
        assert shift>=0
        additions=sum((v*(1-(-2*shift*arb(r).log()).exp()) for r,v in bins),arb(0))
        # At a source endpoint this sum is exactly zero. Else its outward
        # enclosure is strictly positive.
        assert additions>=0
        recovery=delta*(1+additions/vstar).sqrt()
        c=source_c(x);B=arb(1)/2+a*c-1
        alpha=a.sqrt()/2
        def primitive(v):
            z=alpha*arb(v).log()-B/a.sqrt()
            return arb.pi().sqrt()/a.sqrt()*(-(B*B)/a).exp()*z.erfi()
        entrants=primitive(U)-primitive(C)
        margin=recovery-entrants
        assert entrants>0 and margin>floor
        assert margin>q(spec['certified_common_margin'])
        density=a*arb(U).log()/2-arb(1)/2-a*c
        heatgap=4*c-arb(U).log()
        assert density<0 and heatgap>0
        assert arb(row['recovery']).overlaps(recovery)
        assert arb(row['entrant_debit']).overlaps(entrants)
        assert arb(row['margin']).overlaps(margin)
        leaves.append({'L':L,'U':U,'shift':enc(shift),'recovery':enc(recovery),
                       'entrant_integral':enc(entrants),'margin':enc(margin),
                       'density_log_derivative':enc(density),'forward_heat_gap':enc(heatgap)})
    weakest=min(leaves,key=lambda row:float(arb(row['margin']).mid()))
    lower=arb(weakest['margin']).lower()
    rational_numerator=int((lower*10**18).floor().fmpz())-1
    assert Fraction(rational_numerator,10**18)>Fraction(cfg['finite_admission_floor'])
    report={'source':i,'bank_sha256':hashlib.sha256((base/'source_bank.json').read_bytes()).hexdigest(),
            'leaf_count':len(leaves),'weakest_leaf':[weakest['L'],weakest['U']],
            'strict_common_rational_floor':str(Fraction(rational_numerator,10**18)),
            'leaves':leaves}
    reports.append(report)
    print('PASS source',i,'leaves',len(leaves),'weakest',report['weakest_leaf'],'floor',report['strict_common_rational_floor'],flush=True)
assert sum(r['leaf_count'] for r in reports)==56
result={'status':'PASS_ALL_56_RECOVERY_LEAVES_INDEPENDENT_CANCELLED_FORMULA_ARB_256',
        'precision_bits':ctx.prec,'python':sys.version,'python_flint':flint.__version__,
        'scope':'Fresh Arb recovery and integral evaluations from supplied source-bank enclosures. No stored recovery/margin is accepted as a computational premise; supplied margins are only compared afterward.',
        'conditional_inputs':'The supplied P1, M1 and 224 bin enclosures must enclose the exact source weights; a separate bank/Gram reconstruction establishes that premise.',
        'input_core':str(CORE),'input_certificates':str(CERT),
        'input_label':args.input_label,
        'producer_replay_receipt_sha256':hashlib.sha256((CERT/'REPLAY_RESULT.json').read_bytes()).hexdigest() if (CERT/'REPLAY_RESULT.json').exists() else None,
        'time_interval':[cfg['heat'],cfg['upper_heat']],'sources':reports}
(args.output/'recovery_256_receipt.json').write_text(json.dumps(result,indent=2)+'\n')
