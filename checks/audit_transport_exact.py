#!/usr/bin/env python3
"""Independent rational/integer audit of the frozen moving-index evidence.

This is not a fresh reconstruction of the Arb Fourier coefficients or erfi
integrals. It checks exact geometry, integer supports, saved enclosure
inequalities and byte bindings, and records that distinction explicitly.
Only the Python standard library is required. The scientific inputs are read
without alteration; outputs are confined to this agent's audit directory.
"""
from pathlib import Path
from fractions import Fraction as Q
import argparse
import gzip
import hashlib
import json
import math
import re

HERE = Path(__file__).resolve().parent

def read(p):
    p = Path(p)
    if p.suffix == '.gz':
        with gzip.open(p, 'rt') as f:
            return json.load(f)
    return json.loads(p.read_text())

def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def ball(s):
    s = str(s).strip()
    if s.startswith('['):
        a, b = s[1:-1].split('+/-')
        centre, radius = Q(a.strip()), Q(b.strip())
        assert radius >= 0
        return centre - radius, centre + radius
    value = Q(s)
    return value, value

def atan_bounds(q, terms):
    # Alternating-series theorem, with the sign of the first omitted term.
    value = sum((Q((-1)**k, (2*k+1)*q**(2*k+1))
                 for k in range(terms)), Q(0))
    next_term = Q((-1)**terms, (2*terms+1)*q**(2*terms+1))
    return min(value, value + next_term), max(value, value + next_term)

def dec_lower(value, places=18):
    scale = 10**places
    n = value.numerator * scale // value.denominator
    sign = '-' if n < 0 else ''
    n = abs(n)
    return f'{sign}{n // scale}.{n % scale:0{places}d}'

def exact_coverage(initial, chain, final):
    # A separately implemented slab/run census of the initial dyadic cover.
    # Unlike the archived byte-per-cell census, this groups the last coordinate
    # into exact runs, checking both gaps and overlaps before bisection replay.
    depth = max(d for box in initial for d, m in box)
    assert depth <= 6
    size = 1 << depth
    slabs = {}
    covered = 0
    for box in initial:
        assert len(box) == 4
        intervals = []
        for d, m in box:
            assert isinstance(d, int) and isinstance(m, int)
            assert 0 <= d <= depth and 0 <= m < (1 << d)
            step = 1 << (depth-d)
            intervals.append((m*step, (m+1)*step))
        (a0,a1),(b0,b1),(c0,c1),(d0,d1) = intervals
        for a in range(a0,a1):
            for b in range(b0,b1):
                for c in range(c0,c1):
                    slabs.setdefault((a,b,c), []).append((d0,d1))
        covered += (a1-a0)*(b1-b0)*(c1-c0)*(d1-d0)
    assert len(slabs) == size**3 and covered == size**4
    for runs in slabs.values():
        cursor = 0
        for lo, hi in sorted(runs):
            assert lo == cursor < hi
            cursor = hi
        assert cursor == size
    current = initial
    total = 0
    for step in chain['steps']:
        assert step['leaves_before'] == len(current)
        replacements = {}
        for index, axis in step['splits']:
            assert 0 <= index < len(current) and index not in replacements
            assert axis in range(4)
            p = [x[:] for x in current[index]]
            q = [x[:] for x in current[index]]
            d, m = p[axis]
            p[axis] = [d+1, 2*m]
            q[axis] = [d+1, 2*m+1]
            replacements[index] = [p,q]
        fresh = []
        for k, box in enumerate(current):
            fresh.extend(replacements.get(k, [box]))
        assert len(fresh) == step['leaves_after'] == len(current)+len(replacements)
        encoded = (json.dumps(fresh, separators=(',',':'))+'\n').encode()
        assert hashlib.sha256(encoded).hexdigest() == step['geometry_after_sha256']
        current = fresh
        total += len(replacements)
    assert current == final
    return {'initial_elementary_cells':covered, 'exact_bisections':total,
            'final_closed_boxes':len(final), 'closed_union_and_periodic_faces':True}

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--core',type=Path,required=True,
                    help='Scientific input root, containing gram/source and transport/.')
    ap.add_argument('--certificates',type=Path,required=True,
                    help='Replay output root, containing gram/source1 and transport/source1.')
    ap.add_argument('--draft',type=Path,
                    help='Optional source root containing math/multi_anchor_transport.tex.')
    ap.add_argument('--input-label',default='provided_source_bank',
                    help='Human-readable provenance label; does not substitute for input hashes.')
    ap.add_argument('--output',type=Path,default=HERE)
    args=ap.parse_args()
    CORE=args.core.resolve();CERT=args.certificates.resolve()
    args.output.mkdir(parents=True,exist_ok=True)
    cfg = read(CORE/'transport/PROOF_INPUT_BINDINGS.json')
    a,b = Q(cfg['heat']),Q(cfg['upper_heat'])
    X,C,H,W = cfg['X'],cfg['old_support_cutoff'],cfg['tail_start_index'],cfg['W']
    assert (a,b,X,C,H,W) == (Q(156821,1000000),Q(1,5),6000000185827,690988,2400000,72382294738709)
    al,au = atan_bounds(5,80)
    bl,bu = atan_bounds(239,24)
    pil,piu = 16*al-4*bu,16*au-4*bl
    assert Q(3) < pil < piu < Q(22,7)
    assert piu-pil < Q(1,10**100)
    def wall(n,t):
        factor = 4*(n*n-Q(t)/16)
        return factor*pil,factor*piu
    walls={
        'X_minus_x_C_a':Q(X)-wall(C,a)[1],
        'x_C_plus_1_b_minus_X':wall(C+1,b)[0]-X,
        'W_minus_x_H_a':Q(W)-wall(H,a)[1],
        'x_H_plus_1_b_minus_W':wall(H+1,b)[0]-W,
    }
    assert all(value>0 for value in walls.values())
    assert W-1 < 4*pil*H*H < 4*piu*H*H < W
    gap=(b-a)/16
    assert gap==Q(43179,16000000)
    # Independent complete integer decomposition and product support.
    smooth=[]; rough=[]; bins={}
    for n in range(1,C+1):
        r=n
        for p in (2,3,5,7):
            while r%p==0:
                r//=p
        if r==1:
            smooth.append(n)
        if n>1 and math.gcd(n,210)==1:
            rough.append(n)
            e=n.bit_length()-1
            k=16*e+(16*n//(1<<e))-16
            row=bins.setdefault(k,[n,0,0])
            row[0]=min(row[0],n);row[1]+=1;row[2]+=n
    inverse=[n for n in smooth if n<=128]
    product={n*d for n in smooth for d in inverse}
    assert (len(smooth),len(rough),len(inverse),len(product),len(bins)) == (1160,157939,53,3323,224)
    gram_bindings=read(CORE/'gram/source/final_source_bindings.json')
    initial_path=CORE/'gram/source'/gram_bindings['initial_geometry']
    initial=read(initial_path)
    if isinstance(initial,dict):initial=initial['leaves']
    rows=[];cursor=C;total_leaves=0;total_boxes=0
    rational_gram_floors=[Q(1,10**6),Q(1,400000),Q(31,5000000),Q(7,10**6),Q(1,625000)]
    for i,(spec,gspec) in enumerate(zip(cfg['sources'],gram_bindings['sources']),1):
        root=CERT/f'transport/source{i}'
        gramroot=CERT/f'gram/source{i}'
        bank=read(root/'source_bank.json');cover=read(root/'simple_spatial.json')
        review=read(root/'independent_stronger_cover.json')
        gram=read(gramroot/'arb_closed_boxes_report.json')
        fourier=read(gramroot/'fourier_arb_enclosures.json.gz')
        closed_bounds=read(gramroot/'arb_closed_box_lower_bounds.json')
        for data in (bank,cover,review):
            assert data['heat']==str(a) and data['upper_heat']==str(b)
            assert data['delta']==spec['delta'] and data['mix']==spec['mixing']
            assert (data['C'],data['H'],data['X'],data['W'])==(C,H,X,W)
            assert data['start_index']==cursor==spec['start_index']
            assert data['stop_index']==spec['stop_index']
            assert data['anchor_index']==spec['anchor_index']
        assert cover['source_bank_sha256']==review['source_bank_sha256']==sha(root/'source_bank.json')
        assert review['primary_result_sha256']==sha(root/'simple_spatial.json')
        assert [r[0] for r in bank['inverse_abs_upper']]==inverse
        assert {r[0] for r in bank['defect_abs_upper']}==product-{1}
        defect_upper=sum((ball(v)[1] for n,v in bank['defect_abs_upper']),Q(0))
        assert defect_upper<Q(3,1000)
        assert ball(bank['defect_l1_at_zero'])[1]<Q(3,1000)
        for k,r,v,count,label_sum in bank['bins']:
            assert [r,count,label_sum]==bins[k] and ball(v)[0]>0
        assert len(bank['bins'])==224
        leaf_edges=[cursor]
        common=Q(spec['certified_common_margin'])
        assert common>Q(1,790)
        for row,fresh in zip(cover['leaves'],review['fresh_leaf_bounds']):
            assert row['L']==cursor and row['L']<row['U']
            assert (fresh['L'],fresh['U'])==(row['L'],row['U'])
            assert not row['uses_constrained_core_branch'] and not fresh['core_branch']
            assert ball(row['margin'])[0]>common
            assert ball(fresh['margin'])[0]>common
            assert ball(row['density_log_derivative'])[1]<0
            assert ball(row['forward_heat_gap'])[0]>0
            cursor=row['U'];leaf_edges.append(cursor)
        assert len(cover['leaves'])==len(review['fresh_leaf_bounds'])==spec['expected_leaves']
        assert cursor==spec['stop_index']
        assert bank['source_x_formula']==(str(X) if i==1 else f"4*pi*({spec['anchor_index']}^2-1/80)")
        assert fourier['source_x_definition']==gram['source_x_definition']==spec['source_x_definition']
        assert fourier['N']==gram['source_support_cutoff']==C
        assert fourier['heat_t']==gram['heat_t']==str(a)
        assert fourier['delta']==gram['delta']==spec['delta']
        assert fourier['mixing']==gram['mixing']==spec['mixing']
        assert gram['fourier_enclosures_sha256']==sha(gramroot/'fourier_arb_enclosures.json.gz')
        frows=fourier['rows'];scale=fourier['scale_bits']
        assert scale==80 and len(frows)==132901
        assert len({r[0] for r in frows})==len(frows)
        assert all(0<=int(hi)-int(lo)<=2 for idx,lo,hi in frows)
        assert all(0<=idx<math.prod(fourier['shape']) for idx,lo,hi in frows)
        gramfloor=rational_gram_floors[i-1]
        assert ball(gram['certified_minimum_lower_bound_arb'])[0]>gramfloor
        assert len(closed_bounds['rows'])==gram['leaves']==gspec['closed_boxes']
        assert all(Q(int(r[1]),1<<closed_bounds['scale_bits'])>gramfloor for r in closed_bounds['rows'])
        final_path=CORE/'gram/source'/gspec['geometry']
        chain_path=CORE/'gram/source'/gspec['bisection_chain']
        final=read(final_path)
        if isinstance(final,dict):final=final['leaves']
        chain=read(chain_path)
        assert chain['initial_geometry_sha256']==sha(initial_path)
        assert chain['final_geometry_sha256']==sha(final_path)==gram['geometry_sha256']
        coverage=exact_coverage(initial,chain,final)
        assert coverage['final_closed_boxes']==gram['leaves']
        if i>1:
            J=spec['anchor_index']
            assert (J-1)**2<J*J-gap<J*J
        total_leaves+=len(cover['leaves']);total_boxes+=gram['leaves']
        rows.append({'source':i,'closed_leaf_edges':leaf_edges,'common_rational_lower_floor':str(common),
                     'floor_surplus_over_1_790':str(common-Q(1,790)),
                     'source_inverse_defect_upper_less_than':'3/1000',
                     'gram_rational_lower_bound':str(gramfloor),'fourier_rows':len(frows),
                     'maximum_export_interval_width':'2/2^80','geometry':coverage,
                     'bank_sha256':sha(root/'source_bank.json')})
    assert cursor==H and total_leaves==56 and total_boxes==44182
    module=args.draft/'math/multi_anchor_transport.tex' if args.draft else None
    reference_module=CORE/'proof/math/multi_anchor_transport.tex'
    same_module=None
    if module and reference_module.exists():
        same_module=module.read_bytes()==reference_module.read_bytes()
        assert same_module
    result={'status':'PASS_EXACT_TRANSPORT_SUPPORT_COVERAGE_BINDINGS_AND_RECORDED_ENCLOSURES',
            'scope':'Fresh integer/rational checks and independent exact geometry replay. Stored Arb scalar/Fourier enclosures are audited as records, not freshly reconstructed by this script.',
            'not_performed':['Fresh Arb coefficient or inverse-defect reconstruction','Fresh Arb erfi recovery integrals','Fresh full trigonometric box positivity evaluation'],
            'pi_method':'Machin identity, alternating rational arctangent bounds: 80 terms for 1/5 and 24 for 1/239',
            'pi_interval_width_less_than':'1e-100',
            'strict_wall_margin_rational_lower_decimals':{k:dec_lower(v) for k,v in walls.items()},
            'wall_W_is_exact_ceiling':True,'closed_time_interval':[str(a),str(b)],
            'thin_seam_width_at_lower_time_formula':'pi*43179/4000000',
            'sources':rows,'total_spatial_closed_leaves':total_leaves,'total_Gram_closed_boxes':total_boxes,
            'module_unchanged_from_frozen_core':same_module,
            'module_sha256':sha(module) if module else None,
            'input_core':str(CORE),'input_certificates':str(CERT),
            'input_label':args.input_label,
            'producer_replay_receipt_sha256':sha(CERT/'REPLAY_RESULT.json') if (CERT/'REPLAY_RESULT.json').exists() else None}
    (args.output/'exact_transport_audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({k:v for k,v in result.items() if k!='sources'},indent=2))

if __name__=='__main__':
    main()
