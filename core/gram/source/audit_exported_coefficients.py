#!/usr/bin/env python3
"""Check every exported Fourier width and bind it to the five-source receipts.

The Arb reconstruction proves enclosure. This small independent integer-only
audit proves the claimed width of every exported interval; the grid spacing
alone would not prove that width. It does not establish enclosure by itself.
"""
import argparse
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path,
                        help='Existing successful five-source output directory.')
    parser.add_argument('--bindings', type=Path, default=ROOT / 'final_source_bindings.json')
    args = parser.parse_args()
    if sys.flags.optimize:
        raise RuntimeError('Run without -O or PYTHONOPTIMIZE.')
    bindings = json.loads(args.bindings.read_text())
    receipt_path = args.output / 'multi_source_receipt.json'
    receipt = json.loads(receipt_path.read_text())
    assert receipt['status'] == 'PASS_ALL_FIVE_FRESH_SOURCE_ANCHORS'
    assert receipt['heat_t'] == bindings['heat_t'] == '156821/1000000'
    assert receipt['bindings_sha256'] == sha(args.bindings)
    assert len(receipt['sources']) == len(bindings['sources']) == 5
    records = []
    for result, source in zip(receipt['sources'], bindings['sources']):
        assert result['name'] == source['name'] and result['parameters'] == source
        directory = args.output / source['name']
        coefficient_path = directory / 'fourier_arb_enclosures.json.gz'
        with gzip.open(coefficient_path, 'rt') as handle:
            coefficients = json.load(handle)
        report_path = directory / 'arb_closed_boxes_report.json'
        report = json.loads(report_path.read_text())
        assert result['closed_box_report'] == report
        assert report['status'] == 'PASS_FULL_CLOSED_TORUS_ARB_POSITIVITY'
        assert report['fourier_enclosures_sha256'] == sha(coefficient_path)
        for key in ['delta', 'mixing', 'source_x_definition']:
            assert coefficients[key] == report[key] == source[key]
        assert coefficients['heat_t'] == bindings['heat_t']
        assert coefficients['N'] == bindings['source_support_cutoff'] == 690988
        assert coefficients['precision_bits'] == 160
        assert coefficients['scale_bits'] == 80
        rows = coefficients['rows']
        assert len(rows) == 132901 and len({row[0] for row in rows}) == 132901
        widths = [int(high) - int(low) for index, low, high in rows]
        assert min(widths) >= 0 and max(widths) <= 2
        records.append({
            'name': source['name'],
            'coefficients_checked': len(rows),
            'minimum_width_grid_units': min(widths),
            'maximum_width_grid_units': max(widths),
            'enclosure_grid_bits': 80,
            'reconstruction_precision_bits': 160,
            'maximum_width_exact': str(Fraction(max(widths), 1 << 80)),
            'maximum_midpoint_error_bound_exact': str(Fraction(max(widths), 1 << 81)),
            'fourier_enclosures_sha256': sha(coefficient_path),
            'closed_box_report_sha256': sha(report_path),
        })
    audit = {
        'status': 'PASS_EVERY_FINAL_FOURIER_INTERVAL_WIDTH_AND_RECEIPT_BINDING',
        'heat_t': bindings['heat_t'],
        'total_coefficients_checked': sum(r['coefficients_checked'] for r in records),
        'sources': records,
        'multi_source_receipt_sha256': sha(receipt_path),
        'bindings_sha256': sha(args.bindings),
        'scope': 'Checks the width and hash binding of every interval exported by the independently executed Arb reconstruction. Mathematical enclosure is established by that reconstruction, not by this width audit alone.'
    }
    destination = args.output / 'coefficient_enclosure_audit.json'
    destination.write_text(json.dumps(audit, indent=2) + '\n')
    print(audit['status'], audit['total_coefficients_checked'], 'coefficient intervals', flush=True)


if __name__ == '__main__':
    main()
