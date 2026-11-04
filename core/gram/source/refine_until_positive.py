#!/usr/bin/env python3
"""Heuristic subdivisions with rigorous bounds; stops at a certified negative centre."""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse,json,shutil,subprocess,sys,time
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--initial-geometry',type=Path,required=True);p.add_argument('--stages',type=Path,required=True);p.add_argument('--final-geometry',type=Path,required=True);a=p.parse_args();R=Path(__file__).resolve().parent;source=a.source.resolve();stages=a.stages.resolve();stages.mkdir(parents=True,exist_ok=True);geo=a.initial_geometry.resolve();start=time.time();records=[]
subprocess.run(['g++','-O2','-std=c++17',str(R/'exact_integer_jets.cpp'),'-o',str(stages/'integer_jets')],check=True)
for number in range(18):
 stage=stages/f'stage_{number:03d}';stage.mkdir(exist_ok=False)
 shutil.copy2(geo,stage/'input_geometry.json')
 for name in ['fourier_arb_enclosures.json.gz','weight_and_inverse_arb_enclosures.json.gz']:
  shutil.copy2(source/name,stage/name)
 with (stage/'prepare.log').open('w') as log:
  subprocess.run([sys.executable,str(R/'prepare_boxes.py'),'--output',str(stage),'--geometry',str(stage/'input_geometry.json')],check=True,stdout=log,stderr=subprocess.STDOUT)
 subprocess.run([str(stages/'integer_jets'),str(stage/'exact_jet_inputs.txt'),str(stage/'exact_jets.txt')],check=True)
 with (stage/'diagnose.log').open('w') as log:
  subprocess.run([sys.executable,str(R/'diagnose_boxes.py'),'--output',str(stage),'--report',str(stage/'diagnostics.json'),'--next-geometry',str(stage/'next_geometry.json')],check=True,stdout=log,stderr=subprocess.STDOUT)
 d=json.loads((stage/'diagnostics.json').read_text());rec={k:d[k] for k in ['heat_t','delta','mixing','source_x_definition','leaves','inconclusive_count','minimum_lower_bound','minimum_center_enclosure_before_discarded_l1','next_leaves','next_max_dyadic_depth','input_geometry_sha256']};rec['stage']=number;rec['negative_center_count']=len(d['negative_centers']);records.append(rec);(stages/'refinement_history.json').write_text(json.dumps(records,indent=2));print(f'Elapsed {time.time()-start:.2f}s: '+json.dumps(rec),flush=True)
 if d['negative_centers']:
  print('STOP: rigorous negative centre found: '+json.dumps(d['negative_centers'][:5]),flush=True);sys.exit(2)
 if d['inconclusive_count']==0:
  shutil.copy2(stage/'input_geometry.json',a.final_geometry);print('PASS ALL CLOSED BOXES; frozen candidate geometry '+str(a.final_geometry),flush=True);break
 assert d['next_leaves']<=200000
 geo=stage/'next_geometry.json'
else:
 raise RuntimeError('No full certificate after bounded18 refinements')
