#!/usr/bin/env python3
"""Rebuild every finite numerical premise for the .156821 proof from exact inputs.

Stored successful receipts are never mathematical inputs. Exact source
parameters and closed torus geometries are witnesses whose claims are
checked afresh. The accompanying manuscript supplies the analytic proof.
"""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit('Certification requires assertions. Do not use -O or PYTHONOPTIMIZE.')
from pathlib import Path
from fractions import Fraction as F
import argparse, concurrent.futures, hashlib, json, os, shutil, subprocess, time
from flint import arb, ctx

ROOT = Path(__file__).resolve().parent
ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output', type=Path, required=True)
ap.add_argument('--jobs', type=int, default=2, choices=range(1,6))
args = ap.parse_args()
OUT = args.output.resolve()
if OUT == ROOT or ROOT in OUT.parents:
    raise SystemExit('Choose an output directory outside the immutable scientific core.')
if OUT.exists() and any(OUT.iterdir()):
    raise SystemExit('Output directory must be absent or empty.')
OUT.mkdir(parents=True, exist_ok=True)
ENV = os.environ.copy()
ENV['PYTHONDONTWRITEBYTECODE'] = '1'
ENV.pop('PYTHONOPTIMIZE', None)
started = time.monotonic()

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p): return json.loads(Path(p).read_text())
def source_inventory():
    dirs = ('gram/source','transport/source','analytic','separator')
    files = [ROOT/'replay_main.py',ROOT/'requirements.txt',
             ROOT/'transport/PROOF_INPUT_BINDINGS.json',ROOT/'transport/run_transport_tail.py']
    for d in dirs:
        files += [p for p in (ROOT/d).rglob('*') if p.is_file()
                  and '__pycache__' not in p.parts]
    return {str(p.relative_to(ROOT)):sha(p) for p in sorted(set(files))}

before = source_inventory()
(OUT/'SOURCE_INPUT_HASHES.json').write_text(json.dumps(before,indent=2)+'\n')

def run(name, command, cwd=ROOT):
    print('START',name,flush=True)
    t=time.monotonic(); log=OUT/(name+'.log')
    with log.open('w') as handle:
        result=subprocess.run(list(map(str,command)),cwd=cwd,env=ENV,
                              stdout=handle,stderr=subprocess.STDOUT)
    step={'name':name,'return_code':result.returncode,'seconds':time.monotonic()-t,
          'log':log.name,'log_sha256':sha(log)}
    if result.returncode:
        raise RuntimeError('Failed '+name+'; read '+str(log))
    print('PASS',name,'seconds',round(step['seconds'],3),flush=True)
    return step

def gram_task():
    return [run('01_five_gram_sources',[sys.executable,
        ROOT/'gram/source/run_multi_anchor_certification.py',
        '--output',OUT/'gram','--jobs',args.jobs])]

def separator_task():
    dest=OUT/'separator';dest.mkdir()
    for name in ('certify_extended_separator.py','check_extended_geometry.py'):
        shutil.copy2(ROOT/'separator'/name,dest/name)
    return [run('02_all_184_separator_moments',[sys.executable,dest/'certify_extended_separator.py'],dest),
            run('03_closed_separator_geometry',[sys.executable,dest/'check_extended_geometry.py'],dest)]

def analytic_task():
    dest=OUT/'analytic';dest.mkdir()
    result=[run('04_exact_uniform_gauge',[sys.executable,ROOT/'analytic/check_uniform_gauge_01568.py',
                     '--output',dest/'gauge.json'])]
    for bits in (192,256):
        result.append(run('05_centred_moment_'+str(bits),[sys.executable,
            ROOT/'analytic/check_centred_moment_01568.py','--bits',bits,
            '--output',dest/('centred_moment_'+str(bits)+'.json')]))
    return result

with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
    futures=[pool.submit(f) for f in (gram_task,separator_task,analytic_task)]
    steps=[item for future in futures for item in future.result()]

steps.append(run('06_all_transport_tail_and_bindings',[sys.executable,
    ROOT/'transport/run_transport_tail.py','--output',OUT/'transport',
    '--gram-source-root',ROOT/'gram','--gram-certificates',OUT/'gram']))

# Exact common-domain and numerical-premise assembly. These checks bind the
# independently rebuilt modules; the analytic implications remain in the proof.
ctx.prec=256
gram=read(OUT/'gram/multi_source_receipt.json')
assert gram['status']=='PASS_ALL_FIVE_FRESH_SOURCE_ANCHORS'
assert gram['heat_t']=='156821/1000000' and gram['source_support_cutoff']==690988
assert len(gram['sources'])==5
expected=[('4/3125','9999/10000',15684),('1/200','999/1000',8246),
          ('9/500','99/100',7736),('3/50','19/20',6260),('1/5','2/3',6256)]
for source,(delta,mix,boxes) in zip(gram['sources'],expected):
    g=source['closed_box_report']
    assert (g['heat_t'],g['delta'],g['mixing'])==('156821/1000000',delta,mix)
    assert g['source_support_cutoff']==690988 and g['leaves']==boxes
    assert g['structural_Fourier_frequencies']==132901
    assert arb(g['certified_minimum_lower_bound_arb'])>arb(1)/10**6
assert sum(g['closed_box_report']['leaves'] for g in gram['sources'])==44182

sep=read(OUT/'separator/result_0_1_to_1_5.json')
assert sep['X']==6000000185827 and sep['N']==690988
assert sep['t_range']==['0','1/5'] and sep['y_range']==['0','1']
assert sep['precision_bits']==256 and sep['leaves']==17385 and not sep['failures']
assert arb(sep['model_floor'])>arb(1)/100
assert arb(sep['conditional_physical_floor'])>arb(7)/800

gauge=read(OUT/'analytic/gauge.json')
assert gauge['heat_interval']==['98/625','1/5']
assert gauge['X']==6000000185827 and gauge['finite_exterior_W_cap']==120000000000000
assert gauge['all_height_value_error_cap']=='101/100000000'
assert gauge['all_height_derivative_error_cap']=='71/10000000'
assert gauge['all_height_companion_error_cap']=='1/250000000000'
assert gauge['finite_admission_model_floor']=='1/790'
assert len(gauge['gates'])==45 and all(gauge['gates'].values())
def rational(d): return F(int(d['numerator']),int(d['denominator']))
assert rational(gauge['rational_bounds']['admission_reserve'])>F(3,10**7)
for bits in (192,256):
    moment=read(OUT/f'analytic/centred_moment_{bits}.json')
    assert moment['status']=='PASS_UNIFORM_CENTRED_FIRST_MOMENT_01568'
    assert moment['heat_interval']==gauge['heat_interval'] and moment['bits']==bits
    assert moment['X']==gauge['X'] and moment['W_cap']==gauge['finite_exterior_W_cap']
    assert moment['uniform_centred_moment_cap']=='81/4'
    assert moment['centering_logarithm_of_integer']==32
    assert moment['closed_leaf_count']==151 and len(moment['gates'])==914
    assert all(moment['gates'].values()) and arb(moment['maximum_leaf_upper'])<arb(81)/4

transport=read(OUT/'transport/run_receipt.json')
assert transport['status']=='PASS_FRESH_TRANSPORT_TAIL_RECONSTRUCTION'
assert transport['heat']=='156821/1000000' and transport['upper_heat']=='1/5'
assert transport['gram_export_bindings_performed'] is True
cfg=read(ROOT/'transport/PROOF_INPUT_BINDINGS.json')
assert cfg['heat']=='156821/1000000' and cfg['upper_heat']=='1/5'
assert cfg['gauge_minimum_heat']==gauge['heat_interval'][0]
assert F(cfg['heat'])>F(cfg['gauge_minimum_heat'])
assert cfg['X']==gauge['X'] and cfg['W']<gauge['finite_exterior_W_cap']
assert cfg['finite_admission_floor']==gauge['finite_admission_model_floor']
assert cfg['finite_centred_log_moment_cap']==gauge['finite_centred_moment_premise']
assert moment['uniform_centred_moment_cap']==gauge['finite_centred_moment_premise']
assert moment['centering_logarithm_of_integer']==gauge['centering_logarithm_of_integer']==cfg['finite_logarithmic_centre']
assert cfg['recovery_method']=='ordinary'
assert sum(s['expected_leaves'] for s in cfg['sources'])==56
assert all(F(s['certified_common_margin'])>F(1,790) for s in cfg['sources'])
assert F(cfg['euler_tail']['jet_squared_lower'])>F(3,10000)
assert 2*3000175332800-cfg['X']==350479773

interfaces=read(OUT/'transport/transport_tail_interface_receipt.json')
assert interfaces['status']=='PASS_FIVE_SOURCE_TRANSPORT_TAIL_EXACT_BINDINGS_AND_ALL_CLOSED_SEAMS'
assert (interfaces['heat'],interfaces['upper_heat'])==(cfg['heat'],cfg['upper_heat'])
assert (interfaces['X'],interfaces['C'],interfaces['H'],interfaces['W'])==(cfg['X'],690988,2400000,cfg['W'])
assert interfaces['total_closed_leaves']==56 and interfaces['recovery_method']=='ordinary'
assert interfaces['finite_polynomial_floor']=='1/790'
assert len(interfaces['internal_seams'])==4 and interfaces['wall_is_exact_ceiling']
assert all(arb(v)>0 for v in interfaces['exterior_wall_margins'].values())
binding_summaries=[]
for i,source in enumerate(cfg['sources'],1):
    binding=read(OUT/f'transport/bindings/source{i}_final_binding_review_receipt.json')
    assert binding['status']=='PASS_FINAL_SOURCE_GRAM_SPATIAL_PARAMETER_AND_WEIGHT_BINDING'
    assert (binding['heat'],binding['delta'],binding['mixing'])==(cfg['heat'],source['delta'],source['mixing'])
    assert binding['source_x_definition']==source['source_x_definition']
    assert binding['source_support']==690988 and binding['closed_Gram_leaves']==expected[i-1][2]
    assert all(binding[k] for k in ('all_six_export_headers_bound',
        'all_224_Gram_weight_bins_contain_fresh_spatial_bins','P1_M1_vstar_and_total_weight_match',
        'all_53_inverse_absolute_coefficients_crossbound'))
    binding_summaries.append({'source':i,'status':binding['status'],
        'receipt_sha256':sha(OUT/f'transport/bindings/source{i}_final_binding_review_receipt.json')})

after=source_inventory()
if before!=after:
    raise RuntimeError('Scientific source inputs changed during execution.')
result={'status':'PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES',
    'lower_time':'156821/1000000','upper_time':'1/5',
    'X':cfg['X'],'W':cfg['W'],'gram_source_count':5,
    'gram_closed_boxes':[x[2] for x in expected],'total_gram_boxes':44182,
    'structural_fourier_frequencies_per_source':132901,
    'total_reconstructed_fourier_frequencies':664505,
    'spatial_closed_leaves':56,'spatial_floor':'1/790',
    'separator_complex_moments':184,'separator_rectangles':17385,
    'separator_model_floor':sep['model_floor'],
    'separator_physical_floor':sep['conditional_physical_floor'],
    'gauge_domain':['98/625','1/5'],'centred_moment_cap':'81/4',
    'tail_mass_cap':'491/500','tail_jet_squared_floor':'3/10000',
    'source_files_unchanged':True,'elapsed_seconds':time.monotonic()-started,
    'transport_interface_status':interfaces['status'],
    'five_source_binding_receipts':binding_summaries,
    'steps':steps,
    'analytic_dependencies':'Complete derivations in proof/proof_manuscript.tex. Numerical success does not replace those proofs.',
    'external_inputs':'Published Polymath approximation, strip and uniform remote reality; Platt-Trudgian exact finite RH and Lambda <= 1/5.',
    'independence_scope':'Fresh source reconstruction, separate coverage, selected exact integer control rows, separate spatial and full Euler reconstruction. Shared Arb/FLINT; no second full Fourier convolution or external peer review.'}
(OUT/'REPLAY_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
manifest={str(p.relative_to(OUT)):sha(p) for p in sorted(OUT.rglob('*'))
          if p.is_file() and '__pycache__' not in p.parts}
(OUT/'REPLAY_MANIFEST.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES',flush=True)
print('Seconds:',round(result['elapsed_seconds'],3),flush=True)
print('Analytic assembly: proof/proof_manuscript.tex',flush=True)
