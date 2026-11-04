#!/usr/bin/env python3
"""Fresh exact-parameter Gram certificate and independent arithmetic/coverage controls."""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse,subprocess,sys
from fractions import Fraction
from pathlib import Path
R=Path(__file__).resolve().parent
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--heat',required=True,type=Fraction)
p.add_argument('--delta',required=True,type=Fraction)
p.add_argument('--mixing',required=True,type=Fraction)
p.add_argument('--source-anchor-level',type=int)
p.add_argument('--geometry',required=True,type=Path)
p.add_argument('--initial-geometry',type=Path,default=R/'inputs/geometry_initial_01590.json')
p.add_argument('--bisection-chain',required=True,type=Path)
p.add_argument('--output',required=True,type=Path)
a=p.parse_args();assert a.heat>0 and a.delta>0 and 0<a.mixing<1
o=a.output.resolve()
if o.exists():assert not any(o.iterdir()),'Fresh replay output directory must be empty'
else:o.mkdir(parents=True)
parameters=['--heat',str(a.heat),'--delta',str(a.delta),'--mixing',str(a.mixing)]
if a.source_anchor_level is not None:
 assert a.source_anchor_level>0
 parameters.extend(['--source-anchor-level',str(a.source_anchor_level)])
subprocess.run([sys.executable,str(R/'build_fourier.py'),*parameters,'--output',str(o)],check=True)
subprocess.run([sys.executable,str(R/'prepare_boxes.py'),'--output',str(o),'--geometry',str(a.geometry.resolve())],check=True)
subprocess.run(['g++','-O2','-std=c++17',str(R/'exact_integer_jets.cpp'),'-o',str(o/'integer_jets')],check=True)
subprocess.run([str(o/'integer_jets'),str(o/'exact_jet_inputs.txt'),str(o/'exact_jets.txt')],check=True)
subprocess.run([sys.executable,str(R/'verify_boxes.py'),'--output',str(o),*parameters],check=True)
subprocess.run([sys.executable,str(R/'independent_bisection_coverage.py'),'--initial-geometry',str(a.initial_geometry.resolve()),'--chain',str(a.bisection_chain.resolve()),'--final-geometry',str(a.geometry.resolve()),'--receipt',str(o/'independent_bisection_coverage.json')],check=True)
subprocess.run([sys.executable,str(R/'compare_legacy_path.py'),'--output',str(o)],check=True)
print('CERTIFIED SOURCE MODULE',a.heat,'delta',a.delta,'mixing',a.mixing,'output',o)
