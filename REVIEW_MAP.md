# Proof-to-code reading map

This map points to the finite checks; it does not certify the written analytic implications.

- §§4–5, prime-polynomial and box checks: [`core/gram/source/run_multi_anchor_certification.py`](core/gram/source/run_multi_anchor_certification.py).
- §6, separator: [`core/separator/certify_extended_separator.py`](core/separator/certify_extended_separator.py) and [`check_extended_geometry.py`](core/separator/check_extended_geometry.py).
- §3, gauge and centred moment: [`check_uniform_gauge_01568.py`](core/analytic/check_uniform_gauge_01568.py) and [`check_centred_moment_01568.py`](core/analytic/check_centred_moment_01568.py).
- §§4.3 and 8, moving-index and exterior checks: [`core/transport/run_transport_tail.py`](core/transport/run_transport_tail.py) and the postflight checks in [`reproduce.py`](reproduce.py).
- §§7 and 9, compact continuation and critical-time implication: review the [manuscript](https://arxiv.org/abs/2611.06245) and its cited inputs, not just the scripts.
