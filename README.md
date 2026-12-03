# Feynmangon

**A succinct reversible geometric information architecture** — experimental research prototype.

The Feynmangon represents a regular cyclic geometry with approximately 3.215 × 10^381 logical vertices. Its vertex addresses require 1,268 bits. The project investigates exact cyclic navigation, geodesic distance, sparse writable corrections to a procedural information field, multiscale aggregation, and reversible computation.

## Status

Development snapshot, preparing v0.1.0. The full research implementation has been tested in CPU simulation and through a custom serial WebGPU adapter using Aquarius's Pass H coordinate functions. The repository is being assembled; no formal release or claim of priority is made.

## Experimental results

On an Apple Metal 3 WebGPU adapter, the full externally scheduled 15-instruction trace completed 24,990,080 controlled-swap operations (including inverse execution). Both the packed-integer and coordinate implementations reported exact logical and representation-state restoration and zero errors.

| Metric | Packed integer | Aquarius Pass H coordinates |
| --- | ---: | ---: |
| Full round trip | 21.103 s | 46.557 s |
| Active state | 153,784 B | 615,136 B |

The coordinate implementation was about 2.21 times slower and used four times the active state storage in this matched serial experiment. One run per mode; wall time includes host verification and file reads. No physical energy measurement or general-purpose speedup is established.

## Scope

The vertex space is implicit, not independently allocated physical memory. A regular polygon with N sides inscribed in the unit circle has area N sin(2π/N)/2; this project uses the separately specified half-angle area-error criterion documented in its mathematical specification. Logical reversibility is not thermodynamic reversibility. The program is externally scheduled, not autonomous physical particle dynamics. Known arithmetic, Fredkin gates and succinct data structures are building blocks; novelty of the integrated architecture requires further literature review.

## Attribution

Aquarius: https://github.com/aquariuslab/aquarius — upstream geometric codecs and controlled-swap functions. Upstream code is MIT-licensed; preserve applicable notices. Original project licensing is pending owner approval. This private repository is a prepublication working snapshot.

