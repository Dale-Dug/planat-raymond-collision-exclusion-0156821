Planat--Raymond v0.4: compact arXiv ancillary material
Date: 2026-11-03

The main LaTeX source contains the analytic argument. This small ancillary
folder includes two representative checkers and reference metadata from
Dale James Raymond's v0.3 scientific archive, which were not altered for
this revision. The 97MB computational archive cannot be reconstructed from
this compact arXiv folder alone; it contains the complete 5-source Fourier
coefficient enclosures, 44,182 Gram boxes, 17,385 separator rectangles,
56 recovery leaves, input bindings, geometry programs, and execution logs.

FROZEN SOURCE ARCHIVE (user-supplied package):
  Planat_Joint_0156821_v0_3_20261102.zip
  SHA-256: 1d0be87615c1c368fbfff35b76513efe2d4a79263bb8f0328b3462d3a0cb0d29

PUBLIC CERTIFICATE REPOSITORY:
  The authors will insert an immutable repository commit and GitHub Release
  asset URL here before submitting. No repository address is invented.

Selected checkers:
  python3 anc/check_uniform_gauge_01568.py --output gauge_receipt.json
  python3 anc/check_centred_moment_01568.py --bits 256 --output moment_receipt.json

Python 3 and python-flint/Arb are required for the moment checker;
check_uniform_gauge_01568.py uses exact rational Python arithmetic.
See TESTED_ENVIRONMENT.json for the reported fresh replay environment.
Outputs of these checkers alone DO NOT certify the global theorem.

In the full deposited release, specify these reproducible commands:
  python3 replay_main.py --help
  (then invoke the exact release-pinned invocation in its README)
No speculative one-line full replay command is supplied here.

The manuscript's rigor relies on the full published premises, exact
analytic reductions and all directed-interval certificates in the
separately maintained complete archive. Numerical minimisations in
Claude's adversarial audit are not replacements for interval proofs.
