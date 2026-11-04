#!/usr/bin/env python3
"""Independent exact-source and Gram/spatial export binding for each of the five final sources."""
import sys
if not __debug__ or sys.flags.optimize:
 raise SystemExit("Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.")
from pathlib import Path
from fractions import Fraction
import argparse,gzip,hashlib,json
from flint import arb,ctx
ctx.prec=256
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--source',required=True,type=int,choices=[1,2,3,4,5])
ap.add_argument('--gram-root',type=Path,required=True)
ap.add_argument('--gram-certificate',required=True,type=Path)
ap.add_argument('--spatial-bank',required=True,type=Path)
ap.add_argument('--destination',type=Path,required=True)
a=ap.parse_args();root=a.gram_root.resolve();cert=a.gram_certificate.resolve() if a.gram_certificate.is_absolute() else root/a.gram_certificate
bank=json.loads(a.spatial_bank.read_text())
config_path=Path(__file__).resolve().parent.parent/'PROOF_INPUT_BINDINGS.json'
config=json.loads(config_path.read_text());spec=config['sources'][a.source-1]
expected=spec['source_x_definition'];anchor=spec['anchor_index']
delta=spec['delta'];mix=spec['mixing']
if anchor==0:
 expectedX=6000000185827;x=arb(6000000185827);formula='6000000185827'
else:
 expectedX=expected;x=(arb.pi()*4/80)*(80*anchor**2-1);formula=f'4*pi*({anchor}^2-1/80)'
files={};artifacts=[]
for n in ['fourier_arb_enclosures.json.gz','weight_and_inverse_arb_enclosures.json.gz','arb_gram_report.json','exact_jet_metadata.json','arb_closed_boxes_report.json','arb_closed_box_lower_bounds.json']:
 p=cert/n;v=json.load(gzip.open(p,'rt')) if n.endswith('.gz') else json.loads(p.read_text())
 files[n]=hashlib.sha256(p.read_bytes()).hexdigest();artifacts.append(v)
 assert v['heat_t']=='156821/1000000' and v['delta']==delta and v['mixing']==mix
 assert v['source_x_definition']==expected
 assert v.get('N',v.get('source_support_cutoff'))==690988
 if 'X' in v:assert v['X']==expectedX
 if 'source_x_arb' in v:assert arb(v['source_x_arb']).contains(x)
fourier,weights,gram,metadata,report,bounds=artifacts
assert metadata['fourier_enclosures_sha256']==files['fourier_arb_enclosures.json.gz']==report['fourier_enclosures_sha256']
assert bank['heat']=='156821/1000000' and bank['delta']==delta and bank['mix']==mix
assert bank['anchor_index']==anchor and bank['source_x_formula']==formula
assert bank['source_coefficient_count']==bank['C']==690988
assert arb(bank['source_x']).contains(x)
assert arb(gram['P1_arb']).contains(arb(bank['P1'])) and arb(gram['M1_arb']).contains(arb(bank['M1']))
den=1<<weights['scale_bits']
def interval(lo,hi):
 lo,hi=int(lo),int(hi);assert lo<=hi
 return arb(lo+hi)/(2*den)+arb(0,arb(hi-lo)/(2*den))
assert interval(*weights['vstar']).contains(arb(bank['vstar']))
assert interval(*weights['W']).contains(arb(bank['V']))
bins={};total=0
for r,lo,hi in weights['weights']:
 assert r>1;v=interval(lo,hi);assert v>0
 e=r.bit_length()-1;i=16*e+(16*r//(1<<e))-16
 bins[i]=bins.get(i,arb(0))+v;total+=1
assert total==157939 and len(bins)==224
for i,r,v,count,label_sum in bank['bins']:
 assert bins[i].contains(arb(v))
inverse_abs={int(d):arb(v) for d,v in bank['inverse_abs_upper']}
assert len(inverse_abs)==len(weights['inverse'])==53
for d,lo,hi in weights['inverse']:
 assert abs(interval(lo,hi)).contains(inverse_abs[d])
assert report['status']=='PASS_FULL_CLOSED_TORUS_ARB_POSITIVITY'
assert arb(report['certified_minimum_lower_bound_arb'])>arb(1)/10**6
source_hashes={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in [root/'source/build_fourier.py',root/'source/prepare_boxes.py',root/'source/verify_boxes.py',root/'source/run_certification.py']}
assert report['leaves']==len(bounds['rows'])>0
assert [row[0] for row in bounds['rows']]==list(range(report['leaves']))
assert all(Fraction(int(row[1]),1<<bounds['scale_bits'])>Fraction(1,10**6) for row in bounds['rows'])
out={'status':'PASS_FINAL_SOURCE_GRAM_SPATIAL_PARAMETER_AND_WEIGHT_BINDING',
 'source':a.source,'closed_Gram_leaves':report['leaves'],'proof_input_bindings_sha256':hashlib.sha256(config_path.read_bytes()).hexdigest(),'heat':'156821/1000000','delta':delta,'mixing':mix,'source_x_definition':expected,'source_support':690988,
 'source_x_independently_regrouped_arb':x.str(90,more=True),
 'all_six_export_headers_bound':True,'all_224_Gram_weight_bins_contain_fresh_spatial_bins':True,
 'P1_M1_vstar_and_total_weight_match':True,'all_53_inverse_absolute_coefficients_crossbound':True,'closed_torus_lower_bound':report['certified_minimum_lower_bound_arb'],
 'source_hashes':source_hashes,'export_hashes':files,'spatial_bank_sha256':hashlib.sha256(a.spatial_bank.read_bytes()).hexdigest(),
 'scope':'Exact source-coordinate and parameter interface review, all weight-bin crossbindings and all inverse absolute-coefficient bindings. Source positivity is supplied by the separately reviewed complete Gram arithmetic and geometry.'}
a.destination.mkdir(parents=True,exist_ok=True);p=a.destination/f'source{a.source}_final_binding_review_receipt.json';p.write_text(json.dumps(out,indent=2)+'\n')
print('PASS source',a.source,': exact coordinate, all six parameter headers, all224 weight bins, all53 inverse absolute coefficients, and fresh spatial bank binding')
print('receipt',p)
