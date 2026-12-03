# v0.2.0 — Exact geometric information algebra

Research snapshot, 2026-12-02. Builds on the existing v0.1.0 reversible computation prototype without changing the hardware experiment.

## Research results

The independent CPU research extensions are now available in [research/phase13/](../research/phase13/README.md). They do not change the Phase 12 reversible GPU implementation.

- [13A](../research/phase13/A/README.md) and [13B](../research/phase13/B/README.md): exact distance-field correlation and quantized field aggregation.
- [13C](../research/phase13/C/README.md): exact Gram matrices, ranks and rational projections on structured implicit fields of dimension N; two aggregation kernels agree on 171 entries.
- [13D](../research/phase13/D/README.md): scale 1236 has rank N−1024; scale 256 completes the missing modes, establishing full rational span.
- [13E](../research/phase13/E/README.md): exact two-scale cyclic convolution identity f*u + g*v = δ₀, with polynomial-bit-complexity random access to dense coefficients for impulses and sparse targets.
- [13F](../research/phase13/F/README.md): an explicit N-element basis and exact minimization of supplementary support in the spectral quotient. Scale 512 needs one supplementary translate for an impulse rather than the optimum of 768 at scale 256. This does not optimize total support.

The supplement includes source, mathematical arguments, archived receipts and integrity manifests. Fresh local verification completed for A, B, D and E; C and F exceeded the local rerun time budget. The original receipts remain available. No independent replication, physical reversibility, universal compression, general speedup or scientific priority is claimed. 



## Reproduction
Use Python 3.10+ with the standard library; from each phase directory run `python verify.py` without optimization. Original receipts are archived records. Reruns may overwrite receipt.json, so copy it or use a clean checkout. See the [supplement manifest](../research/phase13/SHA256SUMS).

## Scope
N is a mathematical address space, not allocated memory. Full rank is a statement about the translated dictionary's span, not compact representations for arbitrary vectors. Phase 13F minimizes only the supplementary spectral quotient support; efficient extraction of the revised top-basis coefficients and total support remain open. The existing GPU benchmark is separate from the new CPU algorithms. No hardware advantage or priority claim is made.
