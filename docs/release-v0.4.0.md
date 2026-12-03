# v0.4.0 — Streaming geometric observation and spectral precision

Research snapshot through Phase 13L, December 2, 2026 (Pacific time). Additive to v0.3.0. Original phase files, prior release notes, and reversible GPU implementation remain unchanged.

## Research contributions

The [research index](../research/phase13/INDEX.md) now covers Phases 13A–L.

- [13K — Streaming algebraic observation](../research/phase13/K/README.md): direct polynomial moments of native fields at all eight scales, and an exact finite-field sketch maintained from monitored additive coefficient or raw field writes. Under the stated sparsity, initialization and bounded-integer promises, 8k residues suffice for recovery, with O(k) field operations per write and no recovery-time point queries. The conventional direct coefficient sketch is faster and smaller when coefficient writes are available.
- [13L — Spectral observation and precision barriers](../research/phase13/L/README.md): 2k exact complex Fourier measurements determine promised sparse coefficients; finite-precision candidate certificates and a low-frequency precision obstruction quantify the cost. Fewer measurements do not imply fewer bits. The generic numerical decoder failed both full-width raw stencil cases; a structure-aware fallback recovered both. The original k=8 attempt timed out.

Original source and receipts are preserved. Both archive manifests passed; both C++ root solvers compiled locally. A fresh 13K run passed preliminary checks and 20 of 24 matched decodes before the local timeout; its original full PASS receipt combines two invocations. A fresh 13L run reproduced PASS_WITH_LIMITATION (136 successful heterogeneous verification units and two general-decoder failures). These are monitored-update CPU experiments, not physical sensors or efficient initialization of arbitrary unknown fields. No new gate-level or hardware speed advantage is claimed. 



## Reproduction

Use Python 3.10+, a C++ compiler and GMP development headers. For K compile with `g++ -O3 roots.cpp -lgmpxx -lgmp -o roots`, run `python verify.py` (without -O), then `python benchmark_raw.py`. For L install mpmath 1.3.0 and NumPy 2.3.5 (the tested versions), compile with `g++ -O3 -std=c++17 roots.cpp -lgmpxx -lgmp -o roots`, and run `OPENBLAS_NUM_THREADS=1 python verify.py`. Run in copies of the phase directories because verification regenerates receipts. No compiled binaries are included. Historical README statements about public v0.1.0 refer to the original research context.

## Scope and outstanding work

The 13K benchmark at k=12 reports 15,360 versus 3,840 serialized bytes, 44.52 versus 2.88 ms for 28 writes, and 12.115 versus 0.901 s decode time (geometric vs direct coefficient sketch). At k=4 the L spectral method uses 23,064 ideally packed bytes, versus 5,120 byte-aligned bytes for K geometric mode. Comparisons use different observation interfaces and do not establish practical superiority. L does not achieve 2k fixed-width field registers or a general guaranteed numerical decoder. Unknown-field initialization, noise robustness, wider multiscale recovery, and independent replication remain open. Established sparse interpolation, streaming sketches and Fourier/Prony methods underpin this work; scientific priority is not established.

[Complete phase index](../research/phase13/INDEX.md).
