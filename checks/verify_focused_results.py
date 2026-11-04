#!/usr/bin/env python3
"""Review-only integrity check of completed finite certification outputs.

This new 4 November 2026 checker verifies statuses, source/output/log hashes
and the common fresh-data bindings. It does not recompute interval arithmetic
or prove an analytic implication. No historical passing output is a numerical
input to the scientific replay. Without --receipt this program writes nothing.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

if not __debug__ or sys.flags.optimize or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit('Assertions must remain enabled; omit -O and PYTHONOPTIMIZE.')

ROOT = Path(__file__).resolve().parent.parent
MAIN_STATUS = 'PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES'
FINAL_STATUS = 'PASS_COMPLETE_FOCUSED_REPLAY_AND_INTERFACE_CHECKS'
POST_STATUS = 'PASS_FOCUSED_RESULT_STATUSES_HASHES_AND_FRESH_INPUT_BINDINGS'
CHECKS = (
    ('audit_transport_exact.py', 'moving_index/exact_transport_audit.json',
     'PASS_EXACT_TRANSPORT_SUPPORT_COVERAGE_BINDINGS_AND_RECORDED_ENCLOSURES'),
    ('recompute_recovery_256.py', 'moving_index/recovery_256_receipt.json',
     'PASS_ALL_56_RECOVERY_LEAVES_INDEPENDENT_CANCELLED_FORMULA_ARB_256'),
    ('check_separator_tail_interfaces.py', 'separator_tail/interface_check_receipt.json',
     'PASS_TARGETED_INDEPENDENT_INTERFACE_CHECKS'),
    ('check_additional_reserves.py', 'additional_reserves.json',
     'PASS_EXACT_ADDITIONAL_RESERVES'),
)
EXPECTED_STEPS = {
    '01_five_gram_sources', '02_all_184_separator_moments',
    '03_closed_separator_geometry', '04_exact_uniform_gauge',
    '05_centred_moment_192', '05_centred_moment_256',
    '06_all_transport_tail_and_bindings',
}


def need(condition, message):
    if not condition:
        raise SystemExit('Integrity failure: ' + message)


def sha(path):
    with Path(path).open('rb') as handle:
        return hashlib.file_digest(handle, 'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def inside(base, relative):
    path = (base / relative).resolve()
    need(path.is_relative_to(base.resolve()) and path.is_file(),
         'missing or escaping path: ' + str(relative))
    return path


def inventory(base, entries, label):
    need(isinstance(entries, dict) and bool(entries), label + ' inventory is empty or malformed')
    for relative, expected in entries.items():
        need(sha(inside(base, relative)) == expected, label + ' hash: ' + relative)
    return len(entries)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--replay', required=True, type=Path)
    ap.add_argument('--receipt', type=Path,
                    help='Optional new receipt outside the repository; existing files are never overwritten.')
    args = ap.parse_args()
    replay = args.replay.resolve()
    need(replay.is_dir(), 'replay directory does not exist')
    core = ROOT / 'core'
    source = read(ROOT / 'CORE_INPUT_HASHES.json')
    need(len(source) == 44, 'expected 44 frozen scientific inputs')
    inventory(core, source, 'current scientific source')
    actual_core = {str(p.relative_to(core)) for p in core.rglob('*')
                   if p.is_file() and 'proof' not in p.relative_to(core).parts
                   and '__pycache__' not in p.parts}
    need(actual_core == set(source), 'unexpected or missing file outside core/proof/')
    input_record = read(inside(replay, 'SOURCE_INPUT_HASHES.json'))
    need(input_record == source, 'replay used a different scientific inventory')
    manifest_path = inside(replay, 'REPLAY_MANIFEST.json')
    main_manifest_count = inventory(replay, read(manifest_path), 'main output')
    main_path = inside(replay, 'REPLAY_RESULT.json')
    primary = read(main_path)
    need(primary.get('status') == MAIN_STATUS, 'main success marker')
    need(primary.get('source_files_unchanged') is True, 'main source preservation')
    need(primary.get('lower_time') == '156821/1000000' and
         primary.get('upper_time') == '1/5', 'main time domain')
    need(primary.get('total_reconstructed_fourier_frequencies') == 664505 and
         primary.get('total_gram_boxes') == 44182 and
         primary.get('spatial_closed_leaves') == 56 and
         primary.get('separator_complex_moments') == 184 and
         primary.get('separator_rectangles') == 17385, 'main finite counts')
    steps = primary.get('steps', [])
    need(len(steps) == 7 and {s['name'] for s in steps} == EXPECTED_STEPS,
         'main step set')
    for step in steps:
        need(step.get('return_code') == 0, 'main step return code: ' + step['name'])
        need(sha(inside(replay, step['log'])) == step['log_sha256'],
             'main step log: ' + step['name'])

    independent = replay / 'review_independent_checks'
    reports, records = {}, []
    for checker, relative, expected in CHECKS:
        path = inside(independent, relative)
        report = read(path)
        need(report.get('status') == expected, 'additional checker status: ' + checker)
        log = inside(independent, checker + '.log')
        records.append({'checker': checker, 'checker_sha256': sha(ROOT/'checks'/checker),
                        'status': expected, 'receipt': str(path.relative_to(replay)),
                        'receipt_sha256': sha(path), 'log': str(log.relative_to(replay)),
                        'log_sha256': sha(log)})
        reports[checker] = report

    for checker in ('audit_transport_exact.py', 'recompute_recovery_256.py'):
        report = reports[checker]
        need(report.get('producer_replay_receipt_sha256') == sha(main_path),
             'additional checker producer binding: ' + checker)
        rows = report.get('sources', [])
        need([row['source'] for row in rows] == list(range(1,6)),
             'additional checker source set: ' + checker)
        for row in rows:
            bank = inside(replay, 'transport/source%d/source_bank.json' % row['source'])
            need(row['bank_sha256'] == sha(bank),
                 'additional checker source-bank binding: ' + checker)
    exact = reports['audit_transport_exact.py']
    need(exact['total_spatial_closed_leaves'] == 56 and exact['total_Gram_closed_boxes'] == 44182,
         'independent exact audit counts')
    recovery = reports['recompute_recovery_256.py']
    need(recovery['precision_bits'] == 256 and
         sum(row['leaf_count'] for row in recovery['sources']) == 56,
         'independent recovery precision/count')

    moments_path = inside(replay, 'separator/moments_acb_256.json')
    moments = read(moments_path)
    need(moments['X'] == 6000000185827 and moments['N'] == 690988 and
         moments['precision_bits'] == 256 and
         [row['k'] for row in moments['moments']] == list(range(184)),
         'fresh moment-bank parameters')
    sep = read(inside(replay, 'separator/result_0_1_to_1_5.json'))
    geometry = read(inside(replay, 'separator/geometry_result_0_1_to_1_5.json'))
    direct = reports['check_separator_tail_interfaces.py']['separator']
    need(direct['moments_bank_sha256'] == sep['source_moments_sha256'] == sha(moments_path),
         'separator direct check and cover use different moment banks')
    csv_path = inside(replay/'separator', sep['leaf_csv'])
    need(sep['leaf_sha256'] == geometry['csv_sha256'] == sha(csv_path),
         'separator geometry CSV binding')
    need(sep['failures'] == [] and sep['leaves'] == geometry['closed_leaves'] == 17385 and
         sep['t_range'] == geometry['full_t_range'] == ['0','1/5'] and
         sep['y_range'] == geometry['full_y_range'] == ['0','1'] and
         geometry['result'] == 'PASS' and geometry['all_faces_seams_and_corners_covered'] is True,
         'separator complete-cover status')
    need(primary['separator_model_floor'] == sep['model_floor'] and
         primary['separator_physical_floor'] == sep['conditional_physical_floor'],
         'separator main-receipt floor binding')
    need(len(direct['direct_sum_crosschecks']) == 3, 'direct-sum crosscheck count')
    reserve_gates = reports['check_additional_reserves.py']['gates']
    need(len(reserve_gates) == 11 and all(v is True for v in reserve_gates.values()),
         'additional exact reserve gates')

    focused_manifest = replay / 'FOCUSED_OUTPUT_MANIFEST.json'
    focused_manifest_count = None
    if focused_manifest.exists():
        focused_manifest_count = inventory(replay, read(focused_manifest), 'focused output')
    focused_result = replay / 'FOCUSED_REPLAY_RESULT.json'
    if focused_result.exists():
        focused = read(focused_result)
        need(focused.get('status') == FINAL_STATUS and focused.get('main_status') == MAIN_STATUS and
             focused.get('scientific_input_files_unchanged') is True, 'focused wrapper status')
        recorded = {r['checker']: r for r in focused['additional_checks']}
        need(set(recorded) == {r['checker'] for r in records}, 'focused additional-check set')
        for record in records:
            previous = recorded[record['checker']]
            need(previous['checker_sha256'] == record['checker_sha256'] and
                 previous['log_sha256'] == record['log_sha256'], 'focused checker/log binding')

    result = {'status': POST_STATUS, 'main_status': MAIN_STATUS,
              'checker_sha256': sha(Path(__file__)),
              'scientific_input_files': 44, 'scientific_inventory_sha256': sha(ROOT/'CORE_INPUT_HASHES.json'),
              'main_output_manifest_entries_checked': main_manifest_count,
              'main_output_manifest_sha256': sha(manifest_path),
              'main_replay_receipt_sha256': sha(main_path), 'main_step_log_hashes_checked': 7,
              'additional_checks': records, 'separator_moments_sha256': sha(moments_path),
              'separator_leaf_csv_sha256': sha(csv_path), 'fresh_bank_bindings_checked': True,
              'focused_output_manifest_entries_checked': focused_manifest_count,
              'focused_output_manifest_note': ('Checked existing focused manifest.' if focused_manifest_count is not None
                 else 'Not present: a main-driver run is valid without it, and the focused wrapper creates it after this postflight.'),
              'scope': 'Review-only status/hash/input-binding verification; no interval arithmetic or analytic theorem is recomputed.'}
    if args.receipt is not None:
        receipt = args.receipt.resolve()
        need(not receipt.is_relative_to(ROOT), 'receipt must be outside the immutable repository')
        need(not receipt.exists(), 'receipt already exists; choose a new path or omit --receipt')
        receipt.parent.mkdir(parents=True, exist_ok=True)
        with receipt.open('x') as handle:
            handle.write(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))


if __name__ == '__main__':
    main()
