# v0.3.0 — Exact geometric synthesis and sparse recovery

Research snapshot through Phase 13J, December 2, 2026 (Pacific time). Additive to v0.2.0; no changes to the original circuit or GPU implementation.

## Research contributions

The [complete research index](../research/phase13/INDEX.md) now covers Phases 13A–J. The new phases address synthesis complexity and exact sparse recovery:

- [13G — Synthesis support lower bounds](../research/phase13/G/README.md): lower bounds on explicit top-scale support for same-origin one-secondary-translate constructions; an exact random-access orbit-difference oracle.
- [13H — Exact synthesis minima](../research/phase13/H/README.md): top-only nullspace minimum support N/640; unique minimum-support representations below N/1280; exact optimum 3N/5 − 768 for a specified two-point target, versus four translates for a specified four-point stencil. Absolute coefficient access for sparse admissible targets.
- [13I — Regional sparse recovery](../research/phase13/I/README.md): exact reconstruction of promised top-scale k-sparse coefficients for 4k < N/1280 using O(k log N) regional observations and O(k) point observations. Deterministic point-only worst-case detection lower bound ceil(N/4) for the four-sparse class.
- [13J — Algebraic recovery and modular measurement](../research/phase13/J/README.md): at most 4k+1 exact support moments plus 16k point observations, or 8k signed linear moments with no point observations, under the inherited promise. Modular moments reduce high-precision response payload subject to data-dependent prime screening.

All four new phase verifiers completed successfully on a fresh CPU rerun; original receipts and SHA-256 manifests are preserved. These are conditional exact recovery algorithms for specified observation interfaces; efficient acquisition of measurements from unknown raw data, noise robustness, general multiscale recovery and global synthesis optimality remain unresolved. No new GPU, physical reversibility, speed advantage or priority claim. 



## Fresh verification

All supplied per-phase SHA-256 manifests passed before reruns. Fresh local runs of the unchanged verifiers returned PASS: G (15,518 verification units), H (28,783), I (80,789), J (38,311). Counts mix different trials and coordinate checks and do not constitute independent statistical experiments. The archived receipts are not replaced by rerun outputs. The earlier A–F publication status is unchanged.

## Scope

The finite ambient dimension N is not allocated memory. Support minima apply to the stated dictionaries and constructions only. Recovery assumes exact consistent observations of a promised top-scale sparse field; the synthetic full-width observer has precomputed structured information, and neither acquisition from unknown raw data nor noise robustness is demonstrated. Classical interpolation, Newton identities, Hensel lifting and recurrence recovery are established techniques; the adaptation is not a verified priority claim. No claim of a universal speedup, thermodynamic advantage or independent scientific replication.

[Complete phase index](../research/phase13/INDEX.md).
