#!/usr/bin/env python3
"""Bind targeted checks to the freshly reconstructed moment bank and cover."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

if not __debug__ or sys.flags.optimize:
    raise SystemExit('Assertions must be enabled')

ap = argparse.ArgumentParser(description=__doc__)
ap.add_argument('--previous-bank', type=Path, required=True)
ap.add_argument('--fresh-replay', type=Path, required=True)
ap.add_argument('--previous-interface', type=Path, required=True)
ap.add_argument('--fresh-interface', type=Path, required=True)
ap.add_argument('--output', type=Path, required=True)
args = ap.parse_args()


def read(path):
    return json.loads(path.read_text())


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


old_path = args.previous_bank
fresh_path = args.fresh_replay/'separator/moments_acb_256.json'
old, fresh = read(old_path), read(fresh_path)
assert len(old['moments']) == len(fresh['moments']) == 184
assert old['moments'] == fresh['moments']
changed = [k for k in set(old)|set(fresh) if k != 'moments' and old.get(k) != fresh.get(k)]
assert set(changed) <= {'seconds'}
assert old['N'] == fresh['N'] == 690988
assert old['X'] == fresh['X'] == 6000000185827
assert old['precision_bits'] == fresh['precision_bits'] == 256
previous_interface = read(args.previous_interface)
fresh_interface = read(args.fresh_interface)
assert previous_interface['separator']['moments_bank_sha256'] == sha(old_path)
assert fresh_interface['separator']['moments_bank_sha256'] == sha(fresh_path)
assert fresh_interface['status'] == 'PASS_TARGETED_INDEPENDENT_INTERFACE_CHECKS'
assert previous_interface['separator']['direct_sum_crosschecks'] == fresh_interface['separator']['direct_sum_crosschecks']

summary_path = args.fresh_replay/'separator/result_0_1_to_1_5.json'
geometry_path = args.fresh_replay/'separator/geometry_result_0_1_to_1_5.json'
summary, geometry = read(summary_path), read(geometry_path)
leaf_path = args.fresh_replay/'separator'/summary['leaf_csv']
assert summary['source_moments_sha256'] == sha(fresh_path)
assert summary['leaf_sha256'] == geometry['csv_sha256'] == sha(leaf_path)
assert summary['failures'] == [] and summary['leaves'] == geometry['closed_leaves'] == 17385
assert summary['t_range'] == geometry['full_t_range'] == ['0', '1/5']
assert summary['y_range'] == geometry['full_y_range'] == ['0', '1']
assert geometry['result'] == 'PASS' and geometry['all_faces_seams_and_corners_covered'] is True

main_path = args.fresh_replay/'REPLAY_RESULT.json'
main = read(main_path)
assert main['status'] == 'PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES'
assert main['source_files_unchanged'] is True
for step in main['steps']:
    assert step['return_code'] == 0
    assert sha(args.fresh_replay/step['log']) == step['log_sha256']
assert main['separator_model_floor'] == summary['model_floor']
assert main['separator_physical_floor'] == summary['conditional_physical_floor']

out = {
    'status': 'PASS_FRESH_BANK_DIRECT_CHECK_AND_COMPLETE_COVER_BINDING',
    'previous_bank_sha256': sha(old_path), 'fresh_bank_sha256': sha(fresh_path),
    'whole_file_byte_identical': old_path.read_bytes() == fresh_path.read_bytes(),
    'all_184_moment_rows_identical': True, 'differing_metadata_keys': sorted(changed),
    'canonical_moment_rows_sha256': hashlib.sha256(json.dumps(fresh['moments'], sort_keys=True, separators=(',', ':')).encode()).hexdigest(),
    'previous_interface_receipt_sha256': sha(args.previous_interface),
    'fresh_interface_receipt_sha256': sha(args.fresh_interface),
    'direct_sum_checks_rerun_against_fresh_bank': True,
    'fresh_direct_sum_results_identical': True,
    'fresh_model_receipt_sha256': sha(summary_path),
    'fresh_geometry_receipt_sha256': sha(geometry_path),
    'fresh_leaf_csv_sha256': sha(leaf_path),
    'fresh_closed_rectangles': 17385,
    'fresh_model_floor': summary['model_floor'],
    'fresh_physical_floor': summary['conditional_physical_floor'],
    'fresh_main_replay_status': main['status'],
    'fresh_main_replay_receipt_sha256': sha(main_path),
    'all_main_step_log_hashes_and_zero_exit_codes_checked': True,
    'scope': 'Fresh-bank byte/content binding, fresh targeted direct-sum checks, complete separator covering and geometry receipts, and main replay receipt/log hashes. This validates provenance and agreement; the analytical arguments remain separate proofs.'
}
args.output.parent.mkdir(parents=True, exist_ok=True)
args.output.write_text(json.dumps(out, indent=2)+'\n')
print(out['status'])
print('Fresh bank:', out['fresh_bank_sha256'])
print('All 184 moment rows identical; only elapsed-seconds metadata differs.')
print('Fresh targeted checks and all 17385 closed rectangles bound to the same fresh bank.')
