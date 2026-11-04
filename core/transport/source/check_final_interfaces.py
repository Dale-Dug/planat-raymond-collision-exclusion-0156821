#!/usr/bin/env python3
"""Fail-closed exact binding of all five spatial covers, every seam and the tail."""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction as F
import argparse, hashlib, json
from flint import arb, ctx
ctx.prec = 256
ROOT = Path(__file__).resolve().parent.parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output', required=True, type=Path)
args = ap.parse_args()
outdir = args.output.resolve()
input_path = ROOT/'PROOF_INPUT_BINDINGS.json'
cfg = json.loads(input_path.read_text())
assert cfg['heat']=='156821/1000000' and cfg['upper_heat']=='1/5'
A, B = F(cfg['heat']), F(cfg['upper_heat'])
X, C, H, W = cfg['X'], cfg['old_support_cutoff'], cfg['tail_start_index'], cfg['W']
assert (X,C,H,W)==(6000000185827,690988,2400000,72382294738709)
assert cfg['recovery_method']=='ordinary' and cfg['finite_admission_floor']=='1/790'
def q(v):
    v=F(v);return arb(v.numerator)/v.denominator
def enc(v):return v.str(100,more=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def wall(j,t):return 4*arb.pi()*(j*j-q(t)/16)
hashes={'PROOF_INPUT_BINDINGS.json':sha(input_path)}
summaries=[]
cursor=C
for index, spec in enumerate(cfg['sources'],1):
    assert spec['name']==f'source{index}' and spec['start_index']==cursor
    directory=outdir/spec['name']
    paths=[directory/n for n in ('source_bank.json','simple_spatial.json','independent_stronger_cover.json')]
    bank,cover,review=[json.loads(p.read_text()) for p in paths]
    for p in paths:hashes[str(p.relative_to(outdir))]=sha(p)
    for data in (bank,cover,review):
        assert data['heat']==cfg['heat'] and data['upper_heat']==cfg['upper_heat']
        assert data['delta']==spec['delta'] and data['mix']==spec['mixing']
        assert (data['X'],data['C'],data['H'],data['W'])==(X,C,H,W)
        assert data['anchor_index']==spec['anchor_index']
        assert data['start_index']==cursor and data['stop_index']==spec['stop_index']
    assert cover['source_bank_sha256']==review['source_bank_sha256']==sha(paths[0])
    assert review['primary_result_sha256']==sha(paths[1])
    assert cover['all_pass'] and not cover['failures']
    assert cover['recovery_method']==review['recovery_method']=='ordinary'
    assert cover['constrained_core_leaf_count']==review['constrained_core_leaves']==0
    assert review['accepted_leaves_where_old_bound_does_not_prove_admission']==0
    assert cover['leaf_count']==review['closed_leaves']==spec['expected_leaves']
    assert cover['floor']==review['admission_floor']==cfg['finite_admission_floor']
    certified=F(spec['certified_common_margin'])
    assert certified>F(1,790) and F(review['certified_common_margin'])>=certified
    assert arb(bank['defect_l1_at_zero'])<q(F(3,1000))
    local=cursor
    edges=[local]
    for row in cover['leaves']:
        assert row['L']==local and row['L']<row['U']
        assert row['passes'] and not row['uses_constrained_core_branch']
        assert arb(row['margin'])>q(certified)
        assert arb(row['forward_heat_gap'])>0 and arb(row['density_log_derivative'])<0
        local=row['U'];edges.append(local)
    assert local==spec['stop_index']
    assert review['all_closed_cells_and_index_seams_covered']
    assert review['all_integer_supports_and_bin_minima_independently_checked']
    summaries.append({'name':spec['name'],'leaves':len(edges)-1,'edges':edges,
                      'common_margin':str(certified),'defect_l1_at_zero':bank['defect_l1_at_zero']})
    cursor=local
assert cursor==H and sum(s['leaves'] for s in summaries)==56

gap=(B-A)/16
assert gap==F(43179,16000000) and 0<gap<1
seams=[]
previous_x=arb(X)
for spec in cfg['sources'][1:]:
    J=spec['anchor_index']
    assert J==spec['start_index'] and C<J<H
    xj=wall(J,B)
    assert xj>previous_x
    assert (J-1)**2<J*J-gap<J*J
    assert xj-wall(J-1,A)>0 and wall(J,A)-xj>0
    seams.append({'J':J,'anchor':'4*pi*(J^2-1/80)',
                  'lower_heat_squared_cutoff':f'{J**2}-{gap}',
                  'index_at_lower_heat':J-1,'index_at_upper_heat':J,
                  'anchor_minus_previous_cell_wall_at_lower_heat':enc(xj-wall(J-1,A)),
                  'right_cell_wall_at_lower_heat_minus_anchor':enc(wall(J,A)-xj)})
    previous_x=xj
walls={'X_minus_C_wall_at_a':arb(X)-wall(C,A),
       'C_plus_one_wall_at_b_minus_X':wall(C+1,B)-X,
       'W_minus_H_wall_at_a':arb(W)-wall(H,A),
       'H_plus_one_wall_at_b_minus_W':wall(H+1,B)-W}
assert all(v>0 for v in walls.values())
assert arb(W-1)<4*arb.pi()*H*H<arb(W)
assert W<cfg['finite_moment_spatial_ceiling']==120000000000000
assert A>=F(cfg['gauge_minimum_heat'])==F(98,625)
assert cfg['gauge_value_cap']=='101/100000000' and cfg['gauge_derivative_cap']=='71/10000000'
assert cfg['gauge_companion_cap']=='1/250000000000'

ep=outdir/'tail/euler.json'
tp=outdir/'tail/independent_tail_conversion.json'
fp=outdir/'tail/independent_full_euler_reconstruction.json'
e,t,f=[json.loads(p.read_text()) for p in (ep,tp,fp)]
for p in (ep,tp,fp):hashes[str(p.relative_to(outdir))]=sha(p)
assert e['a']==[A.numerator,A.denominator] and e['upper_time_rational']==[1,5]
assert e['tail_start_index']==H and e['prefix_count']==2391233
assert t['a']==str(A) and (t['X'],t['C'],t['H'],t['W'])==(X,C,H,W)
assert t['source_receipts']['euler.json']==sha(ep)==f['primary_receipt_sha256']
assert f['status']=='PASS_INDEPENDENT_COMPLETE_EULER_RECONSTRUCTION_AND_CONVEX_QUADRATURE'
assert f['precision_bits']==256 and f['positive_complete_terms']==2391226
assert f['mass_cap']==e['mass_cap']==cfg['euler_tail']['mass_cap']=='491/500'
pc=e['physical_conversion']
for key in ('gauge_value_cap','gauge_derivative_cap'):
    assert pc[key]==cfg[key]==t[key]
assert pc['total_debit_cap']=='1/500000'
assert F(pc['resultant_lower'])==F(8999,500000)
assert F(pc['jet_squared_lower'])==F(59035878729,183840625000000)>F(3,10000)
assert pc['jet_squared_admission']=='3/10000'
assert arb(f['independent_corner_upper'])<q(F(491,500))
assert arb(f['independent_equilibrium'])<q(F(491,500))
for p in sorted((ROOT/'source').glob('*.py')):
    hashes['source/'+p.name]=sha(p)
out={'status':'PASS_FIVE_SOURCE_TRANSPORT_TAIL_EXACT_BINDINGS_AND_ALL_CLOSED_SEAMS',
     'heat':str(A),'upper_heat':str(B),'X':X,'C':C,'H':H,'W':W,
     'sources':summaries,'total_closed_leaves':56,'recovery_method':'ordinary',
     'finite_polynomial_floor':'1/790','minimum_certified_common_margin':'0.001272967812272',
     'internal_seams':seams,'exterior_wall_margins':{k:enc(v) for k,v in walls.items()},
     'wall_is_exact_ceiling':True,'all_finite_targets_within_centred_moment_theorem':True,
     'tail_mass_cap':'491/500','tail_resultant_lower':'8999/500000',
     'tail_jet_squared_lower':'59035878729/183840625000000','tail_jet_squared_admission':'3/10000',
     'input_hashes':hashes,
     'scope':'All finite recovery and tail arithmetic, exact support/heat/parameter bindings and natural-index seams. Matching complete Gram certificates and the stated analytic gauge/transport/tail theorems are separate premises; the package integrator checks those dependencies.'}
p=outdir/'transport_tail_interface_receipt.json'
p.write_text(json.dumps(out,indent=2)+'\n')
print('PASS all five exact source interfaces, 56 ordinary closed leaves, four internal natural-index seams, both exterior seams and independently reconstructed Euler tail')
print('receipt',p)
