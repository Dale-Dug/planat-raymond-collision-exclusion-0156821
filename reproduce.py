#!/usr/bin/env python3
"""Verify the focused package or reconstruct all finite main-proof premises.

This wrapper preserves the frozen v0.3 scientific driver and its inputs.
Recorded successful arrays are never numerical inputs to a fresh replay.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

if not __debug__ or sys.flags.optimize or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit('Assertions must remain enabled; omit -O and PYTHONOPTIMIZE.')
ROOT=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--verify-only',action='store_true')
ap.add_argument('--output',type=Path)
ap.add_argument('--jobs',type=int,default=2,choices=range(1,6))
args=ap.parse_args()

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def verify_inventory(base,inventory,label):
    for rel,expected in inventory.items():
        p=(base/rel).resolve()
        if not p.is_relative_to(base.resolve()) or not p.is_file() or sha(p)!=expected:
            raise SystemExit(f'{label} integrity failure: {rel}')

source=json.loads((ROOT/'CORE_INPUT_HASHES.json').read_text())
if len(source)!=44:
    raise SystemExit('Expected the exact 44-file frozen scientific inventory.')
verify_inventory(ROOT/'core',source,'Scientific source')
manifest=json.loads((ROOT/'MANIFEST.json').read_text())
verify_inventory(ROOT,manifest,'Package')
print('PASS_FOCUSED_PACKAGE_INTEGRITY_AND_44_SCIENTIFIC_INPUTS',flush=True)
if args.verify_only:
    raise SystemExit(0)
if args.output is None:
    ap.error('--output is required unless --verify-only is supplied')
out=args.output.resolve()
if out==ROOT or out.is_relative_to(ROOT):
    raise SystemExit('Choose an output directory outside this repository.')
if out.exists() and (not out.is_dir() or any(out.iterdir())):
    raise SystemExit('Output directory must be absent or empty.')
env=os.environ.copy()
env['PYTHONDONTWRITEBYTECODE']='1'
started=time.monotonic()
subprocess.run([sys.executable,str(ROOT/'core/replay_main.py'),
                '--output',str(out),'--jobs',str(args.jobs)],check=True,env=env)
main=json.loads((out/'REPLAY_RESULT.json').read_text())
if main.get('status')!='PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES':
    raise SystemExit('The complete main replay did not report its required success marker.')
checks=ROOT/'checks'
ind=out/'review_independent_checks'
ind.mkdir()
tasks=[
 ('audit_transport_exact.py',['--core',str(ROOT/'core'),'--certificates',str(out),
     '--input-label','FOCUSED_RELEASE_FRESH_REPLAY','--output',str(ind/'moving_index')]),
 ('recompute_recovery_256.py',['--core',str(ROOT/'core'),'--certificates',str(out),
     '--input-label','FOCUSED_RELEASE_FRESH_REPLAY','--output',str(ind/'moving_index')]),
 ('check_separator_tail_interfaces.py',['--moments',str(out/'separator/moments_acb_256.json'),
     '--output',str(ind/'separator_tail')]),
 ('check_additional_reserves.py',['--output',str(ind/'additional_reserves.json')])]
receipts=[]
for name,argv in tasks:
    log=ind/(name+'.log')
    print('RUN additional interface check',name,flush=True)
    with log.open('w') as handle:
        subprocess.run([sys.executable,str(checks/name),*argv],check=True,env=env,
                       stdout=handle,stderr=subprocess.STDOUT)
    receipts.append({'checker':name,'checker_sha256':sha(checks/name),
                     'log':str(log.relative_to(out)),'log_sha256':sha(log)})
verify_inventory(ROOT/'core',source,'Scientific source after replay')
postflight_log=ind/'postflight_integrity.log'
postflight_receipt=ind/'postflight_integrity.json'
with postflight_log.open('w') as handle:
    subprocess.run([sys.executable,str(checks/'verify_focused_results.py'),
                    '--replay',str(out),'--receipt',str(postflight_receipt)],
                   check=True,env=env,stdout=handle,stderr=subprocess.STDOUT)
postflight=json.loads(postflight_receipt.read_text())
if postflight.get('status')!='PASS_FOCUSED_RESULT_STATUSES_HASHES_AND_FRESH_INPUT_BINDINGS':
    raise SystemExit('The review-only integrity postflight did not pass.')
result={'status':'PASS_COMPLETE_FOCUSED_REPLAY_AND_INTERFACE_CHECKS',
        'main_status':main['status'],'scientific_input_count':len(source),
        'scientific_input_files_unchanged':True,'additional_checks':receipts,
        'integrity_postflight':{'status':postflight['status'],
            'checker_sha256':sha(checks/'verify_focused_results.py'),
            'receipt':str(postflight_receipt.relative_to(out)),
            'receipt_sha256':sha(postflight_receipt),
            'log':str(postflight_log.relative_to(out)),
            'log_sha256':sha(postflight_log)},
        'elapsed_seconds':time.monotonic()-started,
        'scope':'All finite main-proof stages and four additional interface checks. Analytic proof and adopted published inputs remain separate obligations.'}
(out/'FOCUSED_REPLAY_RESULT.json').write_text(json.dumps(result,indent=2)+'\n')
output_manifest={str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*'))
                 if p.is_file() and '__pycache__' not in p.parts}
(out/'FOCUSED_OUTPUT_MANIFEST.json').write_text(json.dumps(output_manifest,indent=2)+'\n')
print(result['status'],flush=True)
print('Analytic proof: core/proof/proof_manuscript.tex; supporting_proofs/',flush=True)
