#!/usr/bin/env python3
"""Rebuild every coefficient, spatial leaf and Euler tail in a new output directory."""
import sys
if not __debug__ or sys.flags.optimize:
    raise SystemExit('Proof certification requires assertions; do not use python -O or PYTHONOPTIMIZE.')
from pathlib import Path
import argparse, hashlib, json, subprocess, time
ROOT=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output',type=Path,default=ROOT/'fresh_replay')
ap.add_argument('--gram-source-root',type=Path)
ap.add_argument('--gram-certificates',type=Path)
args=ap.parse_args()
out=args.output.resolve();out.mkdir(parents=True,exist_ok=True)
cfg=json.loads((ROOT/'PROOF_INPUT_BINDINGS.json').read_text())
assert bool(args.gram_source_root)==bool(args.gram_certificates)
commands=[];started=time.monotonic()
def run(script,argv,logname):
    cmd=[sys.executable,str(ROOT/'source'/script)]+[str(a) for a in argv]
    print('RUN',script,logname,flush=True)
    with (out/logname).open('w') as log:
        subprocess.run(cmd,check=True,stdout=log,stderr=subprocess.STDOUT)
    commands.append({'script':script,'arguments':[str(a) for a in argv],
                     'log':logname,'log_sha256':hashlib.sha256((out/logname).read_bytes()).hexdigest()})
for s in cfg['sources']:
    dest=out/s['name']
    common=['--heat',cfg['heat'],'--delta',s['delta'],'--mix',s['mixing'],
            '--floor',cfg['finite_admission_floor'],'--anchor-index',s['anchor_index'],
            '--start-index',s['start_index'],'--stop-index',s['stop_index'],
            '--tail-index',cfg['tail_start_index'],'--wall',cfg['W'],
            '--recovery','ordinary','--output',dest]
    run('certify_spatial_general.py',common,s['name']+'_reconstruction.log')
    run('check_spatial_general.py',common,s['name']+'_independent_replay.log')
run('certify_euler_general.py',['--a-num',156821,'--a-den',1000000,
      '--start-index',2400000,'--prefix-count',2391233,'--mass-cap','491/500',
      '--output',out/'tail'],'tail_reconstruction.log')
run('check_tail_general.py',['--heat',cfg['heat'],'--start-index',2400000,
      '--prefix-count',2391233,'--wall',cfg['W'],'--output',out/'tail'],'tail_independent_conversion.log')
run('check_euler_full_reconstruction.py',['--output',out/'tail'],'tail_independent_complete_reconstruction.log')
run('check_final_interfaces.py',['--output',out],'all_interfaces.log')
if args.gram_certificates:
    for index,s in enumerate(cfg['sources'],1):
        run('check_source_binding.py',['--source',index,'--gram-root',args.gram_source_root,
            '--gram-certificate',args.gram_certificates/s['name'],
            '--spatial-bank',out/s['name']/'source_bank.json','--destination',out/'bindings'],
            s['name']+'_gram_binding.log')
receipt={'status':'PASS_FRESH_TRANSPORT_TAIL_RECONSTRUCTION',
         'heat':cfg['heat'],'upper_heat':cfg['upper_heat'],
         'gram_export_bindings_performed':bool(args.gram_certificates),
         'commands':commands,'elapsed_seconds':time.monotonic()-started,
         'scope':'Fresh exact-source reconstruction and exterior certificates. When gram_export_bindings_performed is false, the five complete Gram inputs must be bound separately. Analytic lemmas and global interior/descent inputs are not numerical consequences of this driver.'}
(out/'run_receipt.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(receipt['status'],'seconds',round(receipt['elapsed_seconds'],2),flush=True)
print('Output',out,flush=True)
