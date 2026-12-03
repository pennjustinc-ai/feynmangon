# v0.7.0 — Reversible geometric measurement accumulation

Research snapshot through Phase 13Q, December 2, 2026 (Pacific time). Additive to v0.6.0. Original source, receipts, earlier release notes and the Phase 12 GPU implementation remain intact.

## Contributions

The [research index](../research/phase13/INDEX.md) covers Phases 13A–Q.

- [13P — Reversible modular measurement accumulation](../research/phase13/P/README.md): compiles clean Mersenne modular addition and multiply-accumulate into dual-rail Fredkin gates. The original continuous four-event experiment accumulates eight persistent measurement residues, reverses the gate trace to restore all rails, and decodes the four hidden coefficients from the forward state. Host-side dual-weight evaluation, loading, I/O and decoding remain conventional.
- [13Q — Width-sensitive reversible modular accumulation](../research/phase13/Q/README.md): reduces the full-width adder from 103,587 to 93,327 Fredkin gates and its clean scratch from 8,953 to 5,114 logical bits. A signed b-bit increment uses b(79w−40) forward Fredkins, with w=1279. For the matched four-event replay with increments fitting b=4, forward gates fall from 4,553,690,208 to 12,928,128 (about 352-fold fewer); b=32 uses 103,425,024. All replayed forward residues match the archived state and the inverse restores every rail.

Both archive manifests passed; all required C++ binaries compiled locally. Fresh 13P arithmetic and 13Q verification passed with identical category counts and gate execution totals (5,234 and 8,992 heterogeneous verification units respectively). A fresh 13P continuous-stream attempt regenerated all four weight vectors and passed their comparisons, but exceeded the 35-second local timeout during the runner; its original complete PASS receipt is preserved. The fresh 13Q replay independently reproduces that archived forward state using supplied archived weights, including the original reference circuit, and decodes the result. These are conventional CPU gate simulations, not new GPU experiments, gate-compiled weight generation or physical energy measurements. 



## Reproduction and resource accounting

Use Python 3.10+ and a C++17 compiler with GMP development headers and libraries. Follow each phase README; verify original SHA-256 manifests before running in a separate copy because receipts are regenerated. No binaries or expanded traces are distributed. Original P arithmetic and stream receipts report 6,299,934,696 and 9,107,380,416 simulated Fredkin executions respectively, including reversal. Q's verification reports 15,087,113,624 executions including reference runs and reversals; all Q counts were freshly reproduced. These totals are repeated gate executions, not distinct gates or independent tests. The P stream fresh run was time-limited as noted above; no fresh full-stream P PASS is asserted.

The archived matched Q runner wall times for the reference, b=32 and b=4 streams are 10.833030 s, 0.287845 s and 0.056769 s respectively; these are single CPU replay measurements, not medians, and omit raw weight generation. The replay uses known bounded increments and archived weight vectors, with retained input operands explicitly counted. A full-width signed multiplier covers a smaller input domain than the original full-width canonical unsigned multiplier. No claim of minimum gate or ancillary space, thermodynamic reversibility, hardware acceleration, new physical device or scientific priority is made. Next: reversible compilation of the dual-weight evaluator, clean input preparation and bounded-history replay, actual backend benchmarking with complete resource accounting.

[Complete phase index](../research/phase13/INDEX.md).
