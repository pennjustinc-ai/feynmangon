# v0.8.0 — Reversible measurement generation and Euclidean arithmetic

Research snapshot through Phase 13T, December 2, 2026 (Pacific time). Additive to v0.7.0. Original research, prior receipts and the Phase 12 GPU implementation are preserved.

## Contributions

The [research index](../research/phase13/INDEX.md) covers Phases 13A–T.

- [13R — Reversible structured measurement generation](../research/phase13/R/README.md): generates chart labels, binomial weights and moment powers from coefficient addresses within clean reversible circuits, then accumulates measurements and reverses the complete retained-input rail state. The four-event stream requires 8,383,569,664 forward Fredkin gates, including weight generation and cleanup. Host stencil recognition and decoding remain conventional; arbitrary raw dual-weight evaluation is not yet compiled.
- [13S — Shared-window reversible polynomial generation](../research/phase13/S/README.md): preserves the same measurement map and reduces the matched stream's forward gate count to 4,363,651,432 (3-bit window) or 4,313,434,560 (4-bit window), at the cost of additional clean table workspace. The 4-bit configuration reduces forward gates by 48.549%; the 3-bit configuration offers a lower-memory tradeoff.
- [13T — Reversible variable division and Euclidean transposition](../research/phase13/T/README.md): clean variable-divisor quotient/remainder, fixed-budget Euclidean gcd and single unsigned floor-transposition circuits, including executed full-width tests. Complete weighted floor recursion, signed normalization and mixed-moment contraction remain outstanding.

All three archive manifests passed, all required C++ components compiled, and fresh verification reproduced all category counts and gate totals: 762 (R), 2,705 (S), and 5,450 (T) heterogeneous verification units. The archived receipts are preserved. These are conventional CPU gate simulations, not GPU experiments, physical hardware measurements or a complete reversible raw observer. 



## Fresh verification

| Phase | Verification units | Executed Fredkins including inverse | Fresh result |
| --- | ---: | ---: | --- |
| R | 762 | 25,107,767,516 | PASS |
| S | 2,705 | 38,193,856,404 | PASS |
| T | 5,450 | 21,926,457,180 | PASS |
| Total | 8,917 | 85,228,081,100 | PASS |

All category counts and exact gate totals matched the archived receipts. The gate totals include repeated operations and reference experiments, not distinct gates. Fresh reruns used separate copies; original receipts are unmodified. Build scripts have executable permissions. Use Python 3.10+ with assertions enabled, C++17 and GMP development libraries. Verify archive hashes before rerunning, since generated receipts change.

## Scope and remaining work

R and S generate all structured-write measurement weights within the gate simulation, after host-side stencil recognition. They do not implement arbitrary raw-field observation or reversible decoding. S reduces gate count through a shared table at the cost of additional work bits: 54,549 logical bits for the bitwise baseline, 63,502 for the 3-bit window and 73,734 for the 4-bit window. T implements variable division and individual nonnegative floor-transposition layers, not the full weighted floor-sum algorithm. Full-width Euclidean executions use short public depth budgets, not the generic worst-case schedule. Next research target is reversible full recurrence history with inactive padding, signed normalization and finite-field mixed-moment contraction, followed by raw observation integration and complete resource accounting. No physical energy, speed, priority or independent replication claim is made.

[Complete phase index](../research/phase13/INDEX.md).
