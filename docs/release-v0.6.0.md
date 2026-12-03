# v0.6.0 — Deterministic minimal geometric observation

Research snapshot through Phase 13O. Additive to v0.5.0; prior phases and original reversible circuit/GPU implementation are unchanged.

## Research contributions

The [research index](../research/phase13/INDEX.md) covers Phases 13A–O.

- [13N — Deterministic minimal finite-field observation](../research/phase13/N/README.md): exactly 2k linear field syndromes identify every k-sparse coefficient vector over F_p under the stated geometry, block-size and initialization promises, without the random-cut condition of 13M. Weighted orbit-block cancellation and dual weights enable direct monitored raw-field updates. The 2k lower bound holds for linear observers over the full field alphabet, not all nonlinear or bounded-integer models. Generic raw updates are expensive: the conservative operation bound is O(k^5 log N) field operations.
- [13O — Accelerated deterministic observation](../research/phase13/O/README.md): preserves the same exact map, reducing the conservative generic raw-update bound to O(k^4 log N) field operations by factorizing the Euclidean recurrence, caching public constants and sharing coordinate evaluations. The optional complete-batch stencil recognition path avoids generic dual evaluation for matching patterns. It needs buffered events and is not a general unbuffered-write acceleration. The mutable sketch is still 2k field residues, not 2k total working registers.

Both original archives and receipts are preserved. All archive SHA-256 checks passed and all five C++ components compiled locally. Original receipts report PASS (13N: 28,272 heterogeneous verification units; 13O: 301). Phase 13O's four verification stages were freshly reproduced, including both matched single-write checks and the full raw-stencil experiment. Phase 13N's fresh core and raw-stencil reruns both completed successfully; the combined receipt reproduced all 28,272 verification units with identical category counts. 



## Reproduction

Follow [N's build and verification instructions](../research/phase13/N/README.md) and [O's instructions](../research/phase13/O/README.md). Python 3.10+, C++17 and GMP development headers/libraries are required for full-width checks; run in copies of the phase directories without Python -O to preserve the archived receipts. No compiled executables included. Historical phase README statements about v0.1.0 reflect their original development context. Verify the files using the combined SHA256SUMS-N-O manifest from the research/phase13 directory.

## Measured results and boundaries

Archived N receipt: 28,272 verification units, with generic raw update costs a significant limitation. Archived O receipt: matched full-width single-write speedups of 5.25x and 3.65x at k=4, addresses 123 and 124. Fresh matched O rerun: 12.5588 s vs 3.6135 s (3.48x) at 123, 14.1274 s vs 3.3073 s (4.27x) at 124; setup excluded and measured separately. Fresh four-event run: 11.0187 s generic sequential acquisition, 0.000247 s complete recognized-batch acquisition, 0.1052 s decode, 1.2714 s public setup. These are synthetic CPU workloads, not broad performance or hardware claims. The four-event N time in the O archive is historical, not a fresh matched result. A separate fresh N run passed all 28,272 checks and measured 43.1429 s for four sequential raw writes and 0.1032 s for decode. These N and O full runs were separate executions, not a newly matched performance benchmark. At k=4 the O mutable state is 1,280 bytes, but the main public table is 11,520 bytes and ordinary power-sum vector 1,280 bytes; nominal total of these three arrays is 14,080 bytes, excluding other overhead/workspace. The complete-batch fast path is pattern-dependent and not an arbitrary-data speedup.

## Scope

Deterministic identifiability does not imply deterministic worst-case root factoring or termination; the inherited practical solver uses pseudorandom splitting and retry/time limits. Recovery presumes a correctly initialized complete monitored stream and promised final sparsity; bounded signed integer recovery requires appropriate amplitude bounds. Arbitrary existing-field initialization, noisy recovery, general multiscale recovery, physical reversibility and cleaned-ancilla gate compilation remain open. Known finite differences, Vandermonde interpolation, weighted Euclidean floor sums and related classical techniques underpin the work; independent replication and mathematical priority have not been established.

[Complete phase index](../research/phase13/INDEX.md).
