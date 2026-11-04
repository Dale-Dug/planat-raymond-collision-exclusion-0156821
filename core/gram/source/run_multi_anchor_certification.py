#!/usr/bin/env python3
"""Fresh directed Gram certification for the five exact .156821 source anchors.

All coefficient, weight and inverse data are reconstructed. Only exact closed
geometry is supplied as a witness; its entire coverage is proved again.
This proves finite prime-torus source bounds. The physical heat-flow theorem
also requires the separately supplied recovery, gauge, separator and tails.
"""
import argparse
import concurrent.futures
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--bindings', type=Path, default=ROOT / 'final_source_bindings.json')
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError('Certification requires assertions. Rerun without -O or PYTHONOPTIMIZE.')
    if args.jobs < 1 or args.jobs > 5:
        raise RuntimeError('Choose one to five independent source jobs.')
    output = args.output.resolve()
    if output.exists() and any(output.iterdir()):
        raise RuntimeError('Fresh output directory must be empty.')
    output.mkdir(parents=True, exist_ok=True)
    bindings = json.loads(args.bindings.read_text())
    assert bindings['heat_t'] == '156821/1000000'
    assert bindings['source_support_cutoff'] == 690988
    expected = [
        ('source1', '4/3125', '9999/10000', None),
        ('source2', '1/200', '999/1000', 693000),
        ('source3', '9/500', '99/100', 700000),
        ('source4', '3/50', '19/20', 740000),
        ('source5', '1/5', '2/3', 900000),
    ]
    assert len(bindings['sources']) == len(expected)
    for source, (name, delta, mixture, level) in zip(bindings['sources'], expected):
        assert (source['name'], source['delta'], source['mixing']) == (name, delta, mixture)
        coordinate = ({'kind': 'exact_integer', 'value': 6000000185827}
                      if level is None else
                      {'kind': 'four_pi_times_L_squared_minus_one_eightieth',
                       'L': level, 'formula': '4*pi*(L^2-1/80)'})
        assert source['source_x_definition'] == coordinate
    start = time.monotonic()

    def certify(source):
        name = source['name']
        destination = output / name
        command = [sys.executable, str(ROOT / 'run_certification.py'),
                   '--heat', bindings['heat_t'], '--delta', source['delta'],
                   '--mixing', source['mixing'],
                   '--geometry', str(ROOT / source['geometry']),
                   '--initial-geometry', str(ROOT / bindings['initial_geometry']),
                   '--bisection-chain', str(ROOT / source['bisection_chain']),
                   '--output', str(destination)]
        coordinate = source['source_x_definition']
        if coordinate['kind'] != 'exact_integer':
            command += ['--source-anchor-level', str(coordinate['L'])]
        print('START fresh source', name, flush=True)
        with (output / (name + '.log')).open('w') as log:
            subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
        report = json.loads((destination / 'arb_closed_boxes_report.json').read_text())
        assert report['status'] == 'PASS_FULL_CLOSED_TORUS_ARB_POSITIVITY'
        assert report['heat_t'] == bindings['heat_t']
        assert report['delta'] == source['delta'] and report['mixing'] == source['mixing']
        assert report['source_x_definition'] == coordinate
        assert report['source_support_cutoff'] == 690988
        assert report['geometry_sha256'] == hashlib.sha256((ROOT / source['geometry']).read_bytes()).hexdigest()
        assert report['leaves'] == source['closed_boxes']
        print('PASS', name, report['leaves'], 'closed boxes;', report['certified_minimum_lower_bound_arb'], flush=True)
        return {'name': name, 'parameters': source,
                'closed_box_report': report, 'relative_output': name}

    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(certify, bindings['sources']))
    receipt = {
        'status': 'PASS_ALL_FIVE_FRESH_SOURCE_ANCHORS',
        'heat_t': bindings['heat_t'], 'source_support_cutoff': 690988,
        'sources': results,
        'bindings_sha256': hashlib.sha256(args.bindings.read_bytes()).hexdigest(),
        'runtime_seconds': time.monotonic() - start,
        'scope': 'Five full strong-Gram torus inequalities; complete closed coverage and independent integer controls. Analytic transport and the global heat-flow assembly are separate proof obligations.'
    }
    (output / 'multi_source_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    subprocess.run([sys.executable, str(ROOT / 'audit_exported_coefficients.py'),
                    '--output', str(output), '--bindings', str(args.bindings)], check=True)
    print('PASS ALL FIVE FRESH SOURCE ANCHORS', receipt['runtime_seconds'], 'seconds', flush=True)


if __name__ == '__main__':
    main()
