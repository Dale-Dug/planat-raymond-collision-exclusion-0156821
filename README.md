# Planat–Raymond 0.156821 reproducibility material

> **Historical method archive.** Following [Alpöge’s Lean-verified Riemann Hypothesis proof](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/), the classical constant is Λ = 0 (using Λ ≥ 0). This earlier positive bound is preserved for its method and reproducibility materials, not as the current best bound.

Prepared 4 November 2026 in response to Michel Planat's v0.6 certification
and repository request. This is a computational deposit, not a new paper edition.

## Fixed manuscript and scientific inputs

Michel's supplied v0.6 ZIP, 35-page article PDF, 18-page supplement PDF and
editable main-paper sources are preserved byte for byte. No PDF or TeX has
been edited or recompiled. Their exact identities are in PAPER_IDENTITY.json.
The original archive is in paper/. The original TeX is also copied into
core/proof/ for access alongside the unchanged driver; proof_manuscript.tex
is a byte-identical alias of ms.tex, not a revision.

All 44 scientific input files match the frozen v0.3 inventory in
CORE_INPUT_HASHES.json. The existing reconstruction and additional interface
programs are unchanged. The successful 4 November full replay and its complete
output are retained. Repackaging does not claim a further mathematical run.

MATHEMATICAL_CLARIFICATIONS.txt records two local corrections and the recovery
implementation distinction separately. None changes a numerical certificate,
error allowance, claimed endpoint or theorem construction. The alternative
v0.6.1 editorial revision is not part of this deposit.

## Reproduce the complete finite certification

Use Python 3.12 and a C++17 compiler with signed __int128 support. From this
source directory:

```sh
python3.12 -m venv ../planat-replay-venv
../planat-replay-venv/bin/python -m pip install -r requirements.txt
../planat-replay-venv/bin/python reproduce.py --verify-only
../planat-replay-venv/bin/python reproduce.py --output ../planat-fresh-run --jobs 2
```

Keep assertions enabled. Do not use -O or PYTHONOPTIMIZE. The output directory
must be absent or empty and outside the source directory. Use the root
requirements.txt, which pins the tested python-flint 0.9.0 and NumPy 2.3.5.
The historical core requirements text is retained only for its original hash.
The tested environment was CPython 3.12.14, FLINT 3.6.0 and g++ 13.3.0 on
Linux x86_64. Python, FLINT, NumPy, the compiler and TeX are external tools,
not vendored parts of this project archive.

Expected complete-execution markers:

```text
PASS_ALL_0156821_FINITE_ARITHMETIC_AND_INTERFACES
PASS_COMPLETE_FOCUSED_REPLAY_AND_INTERFACE_CHECKS
```

The wrapper rebuilds every finite main-proof premise, runs all four additional
interface checks on the new output, and verifies their status/hash/data bindings.
The verify-only command checks file integrity, not interval arithmetic. Stored
passing output is never a numerical input to a fresh reconstruction.

The main reconstruction covers five Gram sources, 664505 structural Fourier
coefficients, 44182 closed Gram boxes, 56 recovery leaves, 184 Acb moments,
17385 closed separator rectangles, the rational gauge/centred-moment gates,
and the complete Euler-tail arithmetic. The four additional checks and the
review-only integrity helper are identified in checks/ and the receipts.

To check archived results without recomputing their mathematics:

```sh
python checks/verify_focused_results.py --replay ../reference_outputs
```

In the complete ZIP, reference_outputs/ is beside source/. The source-only
repository does not include those large outputs; obtain the fixed Release ZIP.
The whole full-replay process took 541.971 seconds in the recorded environment.
Timing depends on hardware and load. Complete receipts and logs are included.

## Scope of confirmation

The numerical statements and common-domain bindings match the frozen inputs.
The analytic review found no result-changing defect after the separate local
clarifications. The written analytic implications and adopted published
Polymath/Platt–Trudgian inputs remain part of the proof. Those historical large
computations, the arithmetic library and every machine instruction are not
independently reverified here. The examination was substantially AI-assisted
and is not external human refereeing or an end-to-end formal verification.

The separate direct Arb check in diagnostics/ confirms the new v0.6 scalar
Gram-ceiling figures. It is not a certificate for a lower heat endpoint.

## Stable identity

MANIFEST.json and SHA256SUMS identify this source snapshot. The fixed complete
archive has a separate SHA-256 in the external handoff/checksum files. Its hash
is not written back into the archive, and no archive purports to hash itself.
Public repository/release coordinates are recorded separately when published,
so they do not require rewriting Michel's paper or the frozen scientific files.

The published computational archive is available from the [GitHub release `certificates-0156821-v1`](https://github.com/Dale-Dug/planat-raymond-collision-exclusion-0156821/releases/tag/certificates-0156821-v1). For a quick local integrity check, run `python3.12 reproduce.py --verify-only` (standard library only). This does not run the scientific replay.

No private review correspondence, separate research programme, deferred
exploration or alternative manuscript revision is included. Existing rights
and applicable third-party licences are preserved; see RIGHTS.txt.
