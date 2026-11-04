#!/usr/bin/env python3
"""Directed diagnostics and exact candidate subdivisions; no positivity claim.

Every lower bound is the same rigorous full-box Taylor bound used by the final
verifier. The split-axis score is only a search heuristic. Child boxes must be
re-evaluated and certified separately before they can support a proof.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse
import hashlib
import json
import math
from pathlib import Path
from flint import arb, ctx

ctx.prec = 160
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output', required=True, type=Path)
ap.add_argument('--report', required=True, type=Path)
ap.add_argument('--next-geometry', type=Path)
args = ap.parse_args()
O = args.output
M = json.loads((O/'exact_jet_metadata.json').read_text())
A, A4, boxes = M['multiindices'], M['degree4_multiindices'], M['leaves']
S, F = 1 << M['scale_bits'], 1 << M['fourier_scale_bits']
den = S*S
errors = [int(x) for x in M['jet_error_numerators']]
moments = [int(x) for x in M['fourth_moment_numerators']]
tau = arb(int(M['discarded_tau_numerator']))/F
lo,hi = map(int,M['constant_coefficient'])
c0 = arb(lo+hi)/(2*F)+arb(0,arb(hi-lo)/(2*F))
raw=[]
for line in (O/'exact_jets.txt').read_text().splitlines():
    row=list(map(int,line.split()))
    assert row[0]==len(raw) and len(row)==36
    raw.append(row[1:])
assert len(raw)==len(boxes)
cache={}
bad=[]
new=[]
minimum=None
min_center=None
negative_centers=[]
for index,(box,nums) in enumerate(zip(boxes,raw)):
    depths=tuple(d for d,m in box)
    if depths not in cache:
        h=[arb.pi()/(1<<d) for d in depths]
        hp=[math.prod(h[j]**a[j] for j in range(4))/math.prod(math.factorial(e) for e in a) for a in A]
        remterms=[arb(m)/F*math.prod(h[j]**a[j] for j in range(4))/math.prod(math.factorial(e) for e in a) for a,m in zip(A4,moments)]
        cache[depths]=(hp,remterms)
    hp,rt=cache[depths]
    jets=[arb(z)/den+arb(0,arb(er)/den) for z,er in zip(nums,errors)]
    jets[0]+=c0
    terms=[abs(z).upper()*p for z,p in zip(jets[1:],hp[1:])]
    bound=jets[0].lower()-tau-sum(rt,arb(0))-sum(terms,arb(0))
    if minimum is None or bound.lower()<minimum.lower():minimum=bound
    if min_center is None or jets[0].lower()<min_center.lower():min_center=jets[0]
    center_upper=jets[0].upper()+tau
    if center_upper<0:
        negative_centers.append({'leaf':index,'geometry':box,'rigorous_T_center_upper':str(center_upper)})
    if bound>arb(1)/1000000:
        new.append(box)
        continue
    scores=[]
    for j in range(4):
        score=sum((z*(1-arb(1)/(1<<a[j])) for a,z in zip(A[1:],terms)),arb(0))
        score+=sum((z*(1-arb(1)/(1<<a[j])) for a,z in zip(A4,rt)),arb(0))
        scores.append(score)
    axis=max(range(4),key=lambda j:float(scores[j].mid()))
    assert box[axis][0]<12
    bad.append({'leaf':index,'geometry':box,'rigorous_T_lower_bound':str(bound),
                'center_enclosure_before_discarded_l1':str(jets[0]),
                'split_axis_search_heuristic':axis})
    for side in (0,1):
        child=[list(v) for v in box]
        d,m=child[axis]
        child[axis]=[d+1,2*m+side]
        new.append(child)
report={'scope':'Diagnostic exact directed bounds. A failed lower bound is inconclusive; a negative rigorous centre upper bound disproves positivity at that centre.',
        'heat_t':M['heat_t'],'delta':M['delta'],'mixing':M['mixing'],'source_x_definition':M['source_x_definition'],'leaves':len(boxes),'inconclusive_count':len(bad),
        'minimum_lower_bound':str(minimum),'minimum_center_enclosure_before_discarded_l1':str(min_center),
        'negative_centers':negative_centers,'inconclusive_boxes':bad,
        'next_leaves':len(new),'next_max_dyadic_depth':max(d for b in new for d,m in b),
        'input_geometry_sha256':M['geometry_sha256'],
        'fourier_enclosures_sha256':M['fourier_enclosures_sha256'],
        'exact_jets_sha256':hashlib.sha256((O/'exact_jets.txt').read_bytes()).hexdigest()}
args.report.write_text(json.dumps(report,indent=2)+'\n')
if args.next_geometry:
    args.next_geometry.write_text(json.dumps(new,separators=(',',':'))+'\n')
print(json.dumps({k:v for k,v in report.items() if k not in ('inconclusive_boxes','negative_centers')},indent=2))
print('rigorously negative centers:',len(negative_centers))
