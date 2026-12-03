# v0.11.0 — Geometry-compiled reversible Euclidean history

Research snapshot through Phase 13Z, December 2, 2026 (Pacific time). Additive to v0.10.0; earlier source, receipts and GPU experiments are preserved.

## Contributions

The [research index](../research/phase13/INDEX.md) covers Phases 13A–Z.

- [13Y — Fixed-geometry reversible prefix evaluation](../research/phase13/Y/README.md): uses one runtime recurrence and verified public baseline for a private cutoff. The archived degree-one full-width comparison reduces forward gates by 50.38% and logical bits by 42.02% relative to the equivalent 13X case. Full-depth geometric projections are not executed polynomial circuits.
- [13Z — Geometry-compiled Euclidean integer history](../research/phase13/Z/README.md): specializes the reversible integer core to public divisors, multipliers and per-layer widths. The archived actual 761-layer lane executes 63,415,622,827 forward Fredkins and exactly restores its state after cleanup (126,831,245,654 roundtrip). The nine-lane integer-history projection with cleanup is 1,141,481,211,092 gates, versus the earlier 10,990,100,089,674 fixed-width integer-core projection. These are component counts, not end-to-end speedups. Polynomial contraction and full generic observation remain outstanding.

Both archive manifests passed; all C++ components compiled. Fresh Y verification reproduced all 514 gate cases (38,529,773,138 roundtrip gates) and 72 conventional geometry residues. Fresh Z verification reproduced all 2,751 small and short full-width cases (3,123,024,584 roundtrip gates), nine-lane resource projections and 72 conventional contraction residues. The original 761-layer gate execution receipt is preserved but that long run was not freshly repeated. All 31 directly transferred original files matched their Git blob hashes. The 5,885,006-byte deterministic Z schedule receipt was too large for the connector transfer; its exact generator, inputs and checksum are included, and a fresh local regeneration matched the original byte-for-byte. See [regeneration instructions](../research/phase13/Z/REGENERATE-GEOMETRY.md). No physical hardware, energy or scientific priority claim is made.



## Verification boundaries

| Phase | Archived cases | Fresh gate cases | Fresh roundtrip gates |
| --- | ---: | ---: | ---: |
| Y | 514 | 514 | 38,529,773,138 |
| Z | 2,752 | 2,751 | 3,123,024,584 |
| Total | 3,266 | 3,265 | 41,652,797,722 |

The fresh cases include correctly flagged incomplete histories. Z's archived 761-layer full-depth lane uses 14,278,796 allocated logical bits, with all inverse rails restored; the archived receipt reports 177.002 seconds of CPU simulation. Only one lane was actually executed at full depth; eight others are projections/conventional checks. The Z integer history uses public constants and tapered widths and does not execute the polynomial contraction. The Y baseline is a trusted public precomputation. These are gate simulations and exact analytical results, not a demonstrated physical computer, universal observer or end-to-end advantage.

## Reproduction

Use Python 3 with assertions enabled, C++17 and GMP development headers. Follow phase-specific build/test instructions. Original manifests are unchanged. Before checking the Z manifest, regenerate the large deterministic geometry receipt as described in [REGENERATE-GEOMETRY.md](../research/phase13/Z/REGENERATE-GEOMETRY.md). Run experiments in a separate copy to preserve original receipts.

Next research target: combine the geometry-compiled integer history with bounded-width reversible polynomial contraction, integrate the generic dual observer, and account for total resources. This closes the A–Z sequence of Phase 13 research snapshots, not the full Feynmangon research program.
