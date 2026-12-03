# Feynmangon research index — Phases 13A–Z

Self-contained research snapshots, using Python 3.10+ standard library. Historical phase READMEs are preserved verbatim; their statements about the then-public v0.1.0 describe the original development context, not the current repository status.

| Phase | Research focus |
| --- | --- |
| [13A](A/README.md) | Exact geometric correlation |
| [13B](B/README.md) | Quantized aggregation |
| [13C](C/README.md) | Exact linear algebra |
| [13D](D/README.md) | Spectral capacity |
| [13E](E/README.md) | Constructive information synthesis |
| [13F](F/README.md) | Spectral-quotient support minimization |
| [13G](G/README.md) | Support lower bounds and orbit differences |
| [13H](H/README.md) | Exact synthesis minima and absolute coefficients |
| [13I](I/README.md) | Exact regional sparse recovery |
| [13J](J/README.md) | Algebraic recovery and modular measurements |
| [13K](K/README.md) | Streaming algebraic observation |
| [13L](L/README.md) | Spectral observation and precision barriers |
| [13M](M/README.md) | Exact finite-field observation by lattice-reduced charts |
| [13N](N/README.md) | Deterministic minimal finite-field observation |
| [13O](O/README.md) | Accelerated deterministic observation |
| [13P](P/README.md) | Reversible modular measurement accumulation |
| [13Q](Q/README.md) | Width-sensitive reversible modular accumulation |
| [13R](R/README.md) | Reversible structured measurement generation |
| [13S](S/README.md) | Shared-window reversible polynomial generation |
| [13T](T/README.md) | Reversible variable division and Euclidean transposition |
| [13U](U/README.md) | Reversible degree-two mixed-moment contraction |
| [13V](V/README.md) | Continuous reversible floor recursion |
| [13W](W/README.md) | Generalized reversible mixed moments |
| [13X](X/README.md) | Continuous reversible restricted polynomial sums |
| [13Y](Y/README.md) | Fixed-geometry reversible prefix evaluation |
| [13Z](Z/README.md) | Geometry-compiled Euclidean integer history |

## Reproducibility

Run `python verify.py` (without -O) inside a copy of each phase directory. Verifiers regenerate receipt.json; do not overwrite the archived original when checking its integrity. From this directory run `sha256sum -c SHA256SUMS` for the original A–F supplement and `sha256sum -c SHA256SUMS-G-J` for the new G–J files. A–F publication audit: A/B/D/E passed, C/F timed out. Fresh G/H/I/J reruns all passed. K/L archive manifests passed and both C++ solvers compiled. Fresh K rerun reached 20/24 matched decodes before timeout; the archived full receipt is PASS. Fresh L reproduced PASS_WITH_LIMITATION (136 successful units and two generic raw-stencil decoder failures). Check new archives with `sha256sum -c SHA256SUMS-K-L`. M archive manifest passed; a fresh local run reproduced PASS_CONDITIONAL with 736 verification units and matching category counts. Check the new archive with `sha256sum -c SHA256SUMS-M`. N/O archive manifests passed and all C++ components compiled; archived N and O receipts report PASS. Fresh O verification completed all four stages, reproducing 301 units. Fresh N verification completed both stages, reproducing all 28,272 units with identical category counts. Check the new archives with `sha256sum -c SHA256SUMS-N-O`. P/Q archive manifests passed and all C++ components compiled. Fresh P arithmetic and Q verification reproduced 5,234 and 8,992 units respectively with identical counts and gate totals. Fresh P continuous-stream weight generation passed, but the full runner exceeded the local timeout; the archived complete PASS is preserved. Fresh Q includes matched replay and decoding of the archived stream weights. Check new archives with `sha256sum -c SHA256SUMS-P-Q`. R/S/T archive manifests passed and all C++ components compiled. Fresh R/S/T verification completed in full with matching category counts and gate totals (762, 2,705 and 5,450 units respectively). Check the new archives with `sha256sum -c SHA256SUMS-R-T`. Follow each phase README for its build and test commands. U/V archive manifests passed and required C++ components compiled. Fresh U passed 1,965 contraction checks before timeout; the archived complete PASS is preserved. Fresh V completed all four batches with 2,438 cases and matching gate totals. Check new archives with `sha256sum -c SHA256SUMS-U-V`. W/X archive manifests passed and both C++ interpreters compiled. Fresh W reproduced four batches (1,329 cases) before the execution limit; three remaining batches were not freshly reproduced. Fresh X reproduced all five small/intermediate-width batches (3,017 cases); three full-width batches were not rerun. Both archived complete PASS receipts are preserved. Check the new archives with `sha256sum -c SHA256SUMS-W-X`. Y/Z archive manifests passed and required C++ components compiled. Fresh Y reproduced all 514 cases and fresh Z reproduced 2,751 small/short cases; both conventional geometry checks passed. The archived actual 761-layer Z run is preserved but was not freshly rerun. Before checking Z's original manifest, regenerate its large deterministic receipt using `python3 verify.py geometry` in Z (see [instructions](Z/REGENERATE-GEOMETRY.md)). These are internal checks, not independent replication.

The new algorithms are CPU-based and do not modify the earlier reversible GPU implementation. See [release notes](../../docs/release-v0.11.0.md) for scope and limitations.
