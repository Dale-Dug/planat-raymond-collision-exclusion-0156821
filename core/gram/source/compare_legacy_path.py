#!/usr/bin/env python3
"""Compare all original-Q64 and generalized jets on the original 4448 boxes.

Uses the same freshly rebuilt coefficients at the stated exact parameters, but runs the untouched
older preparation and native accumulation programs from base_source. Those
programs independently perform the dense depth-five census. Also checks
all final lattice trigonometric entries by Arb sin_pi/cos_pi at exact rational angles.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path
from flint import arb,ctx

ctx.prec=192
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--output',required=True,type=Path)
args=ap.parse_args()
root=Path(__file__).resolve().parent
out=args.output.resolve()
geometry=root/'inputs/geometry_initial_01595.json'
stage=out/'legacy_comparison'
old,new=stage/'original',stage/'generalized'
for dest in(old,new):
    dest.mkdir(parents=True,exist_ok=True)
    shutil.copy2(out/'fourier_arb_enclosures.json.gz',dest/'fourier_arb_enclosures.json.gz')


def invoke(command,log):
    with log.open('w')as f:
        subprocess.run(command,check=True,stdout=f,stderr=subprocess.STDOUT)


for code,dest in((root/'base_source',old),(root,new)):
    invoke([sys.executable,str(code/'prepare_boxes.py'),'--output',str(dest),'--geometry',str(geometry)],dest/'prepare.log')
    subprocess.run(['g++','-O2','-std=c++17',str(code/'exact_integer_jets.cpp'),'-o',str(dest/'integer_jets')],check=True)
    subprocess.run([str(dest/'integer_jets'),str(dest/'exact_jet_inputs.txt'),str(dest/'exact_jets.txt')],check=True)
assert (old/'exact_jets.txt').read_bytes()==(new/'exact_jets.txt').read_bytes()
oldmeta=json.loads((old/'exact_jet_metadata.json').read_text())
newmeta=json.loads((new/'exact_jet_metadata.json').read_text())
assert len(oldmeta['leaves'])==len(newmeta['leaves'])==4448
for key in oldmeta:
    assert oldmeta[key]==newmeta[key],key
oldinput=(old/'exact_jet_inputs.txt').read_text().splitlines()
newinput=(new/'exact_jet_inputs.txt').read_text().splitlines()
assert oldinput[0]+' 64'==newinput[0]
assert oldinput[1:]==newinput[1:]

with (out/'exact_jet_inputs.txt').open()as f:
    modes,boxes,jets,Q=map(int,f.readline().split())
    f.readline()
    co=list(map(int,f.readline().split()))
    si=list(map(int,f.readline().split()))
assert Q>=64 and Q&(Q-1)==0 and len(co)==len(si)==Q
S=1<<44
for q in range(Q):
    angle=arb(2*q)/Q
    assert abs(angle.cos_pi()-arb(co[q])/S)<arb(2)/S
    assert abs(angle.sin_pi()-arb(si[q])/S)<arb(2)/S
oldco=list(map(int,oldinput[2].split()))
oldsi=list(map(int,oldinput[3].split()))
stride=Q//64
assert co[::stride]==oldco and si[::stride]==oldsi
final_meta=json.loads((out/'exact_jet_metadata.json').read_text())
receipt={'heat_t':final_meta['heat_t'],'delta':final_meta['delta'],'mixing':final_meta['mixing'],'source_x_definition':final_meta['source_x_definition'],'source_support_cutoff':final_meta['N'],'status':'PASS_ORIGINAL_Q64_AND_GENERALIZED_PATH_AGREE',
         'comparison_closed_boxes':4448,'jets_per_box':35,
         'all_integer_jets_identical':True,'all_original_metadata_identical':True,
         'integer_jet_sha256':hashlib.sha256((old/'exact_jets.txt').read_bytes()).hexdigest(),
         'comparison_geometry_sha256':hashlib.sha256(geometry.read_bytes()).hexdigest(),
         'fresh_Fourier_sha256':hashlib.sha256((out/'fourier_arb_enclosures.json.gz').read_bytes()).hexdigest(),
         'final_angular_grid_size':Q,'all_final_trig_entries_independently_enclosed':True,
         'all_Q64_subgrid_entries_equal_original_Q64_entries':True,
         'trig_check_precision_bits':ctx.prec,
         'scope':'Regression and independent exact arithmetic controls for the lattice extension; final positivity comes from the separate directed closed-box verifier.'}
(out/'legacy_and_trig_comparison.json').write_text(json.dumps(receipt,indent=2)+'\n')
print(json.dumps(receipt,indent=2))
