# v0.5.0 — Exact geometric observation with lattice-reduced charts

Research snapshot through Phase 13M, December 2, 2026 (Pacific time). Additive to v0.4.0; all earlier sources and release notes remain unchanged.

## Research contribution

[13M — Exact finite-field observation by lattice-reduced charts](../research/phase13/M/README.md) achieves conditional exact recovery with 2k fixed-width 1279-bit field residues, down from 8k in Phase 13K. A bijective LLL-derived address relabeling reduces the stencil width to W/N ≈ 7.4 × 10^−187; on a no-wrap chart, triangular moment conversion yields ordinary sparse moments without reconstructing the fourfold intermediate support. The observer accepts monitored raw field or structured additive writes, uses O(k) field operations per event, and needs no point queries during decoding. At k=12 its register payload is 3840 byte-aligned bytes, matching the conventional direct coefficient sketch (excluding offset and configuration).

For fixed final support independent of a uniformly random chart offset, the probability of an unsafe coefficient is at most min(1,kW/N). This is a mathematical cut-failure bound, not a measured reliability rate. A deterministic majority fallback uses 2k(2k+1) registers. The original receipt and a fresh local run both report PASS_CONDITIONAL with 736 heterogeneous verification units; the forced-cut case was rejected. The finite-field root solver has capped retries and may fail or time out. No arbitrary pre-existing-field initialization, universal recovery, gate-level reversibility, or physical speedup is established. 



## Verification and reproduction

All seven supplied archive SHA-256 entries passed. The inherited C++ root solver compiled with GMP. A first fresh invocation reached all 18 matched trial markers but exceeded a 15-second timeout; a second fresh invocation completed in 17.865 seconds and returned PASS_CONDITIONAL, 736 verification units, matching the archived category counts, with forced-cut rejection. Original receipts and log are preserved byte-for-byte. The reproduced timings are illustrative single-host measurements, not robust performance estimates.

Use Python 3.10+ and a C++ compiler with GMP development libraries. In a copy of the M directory, first run `sha256sum -c SHA256SUMS`, then `g++ -O3 roots.cpp -lgmpxx -lgmp -o roots` and `python verify.py` (without -O). Rerunning changes receipt timing fields. No compiled executable is distributed.

## Benchmark context

The archived matched full-width synthetic four-point raw stencil benchmark at k=4 reports median decode 97.35 ms (chart) versus 1599.42 ms (13K geometric), and 1280 versus 5120 bytes of measurement registers. The fresh run reproduced this narrow comparison (122.30 vs 1881.70 ms). These are three-trial illustrative medians for the specified stencil family, excluding setup and not a general speedup claim. The conventional direct coefficient sketch remains a different access model.

## Scope

Conditional no-wrap recovery assumes bounded integer coefficients, promised sparsity, correct initialization and complete monitored writes. Adversarial support selected after the chart offset may invalidate the condition. The LLL search is heuristic but the resulting congruences and width bound are checked exactly. The unsafe region bound excludes root-solver and implementation failures. Deterministic near-2k storage, multiscale recovery, retrospective acquisition and independent replication remain open. Established LLL, finite differences and finite-field sparse interpolation underpin the work; scientific priority is not established.

[Complete phase index](../research/phase13/INDEX.md).
