#!/usr/bin/env python3
"""Independent exact census of all depth-six elementary cells.

This intentionally uses the older dense-occupancy method, rather than the
volume/sweep method used by prepare_boxes.py. Every leaf is a closed dyadic
box, so its elementary cells include their boundaries as well.
"""
import sys as _cert_sys
if not __debug__ or _cert_sys.flags.optimize:
    raise SystemExit('Certification requires active assertions; omit -O and PYTHONOPTIMIZE.')
import argparse
import hashlib
import itertools
import json
from pathlib import Path

ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--geometry',required=True,type=Path)
ap.add_argument('--receipt',required=True,type=Path)
args=ap.parse_args()
data=json.loads(args.geometry.read_text())
boxes=data.get('leaves',data) if isinstance(data,dict) else data
depth=max(d for box in boxes for d,m in box)
assert depth<=6
size=1<<depth
occupied=bytearray(size**4)
count=0
for box in boxes:
    assert len(box)==4
    ranges=[]
    for d,m in box:
        assert isinstance(d,int) and isinstance(m,int)
        assert 0<=d<=depth and 0<=m<(1<<d)
        step=1<<(depth-d)
        ranges.append(range(m*step,(m+1)*step))
    for a,b,c,d in itertools.product(*ranges):
        i=((a*size+b)*size+c)*size+d
        assert occupied[i]==0,('overlap',a,b,c,d)
        occupied[i]=1
        count+=1
assert count==size**4 and all(occupied)
out={'status':'PASS_INDEPENDENT_DENSE_CLOSED_COVER','boxes':len(boxes),
     'dyadic_depth':depth,'axis_grid_size':size,'elementary_cells_checked':count,
     'all_cells_covered_exactly_once':True,
     'geometry_sha256':hashlib.sha256(args.geometry.read_bytes()).hexdigest(),
     'scope':'Exact coverage and disjoint-interior check only; no numerical positivity inferred from geometry.'}
args.receipt.write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
