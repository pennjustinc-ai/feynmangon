# Feynmangon

**A succinct reversible geometric information architecture** — experimental research prototype.

The Feynmangon represents a cyclic graph with approximately 3.215 × 10^381 logical vertices and 1,268-bit addresses. It investigates exact cyclic navigation, geodesic distance, sparse writable corrections to a procedural information field, multiscale aggregation, and reversible computation.

## Status

Private development snapshot, preparing v0.1.0. The full research implementation has been tested in CPU simulation and through a custom serial WebGPU adapter using Aquarius's Pass H coordinate functions. This initial repository includes a mathematical certificate, reversible boundary-increment circuit, and benchmark records. The remaining research implementation is being staged separately; no formal release or claim of priority is made.

## Quick start

Python 3.10+ (standard library only):

```sh
cd circuits
python phase1.py
python certify_area.py
```

See [mathematical specification](mathematics/specification.md), [benchmark receipts](benchmarks/README.md), and [roadmap](docs/roadmap.md).

## Experimental results

On an Apple Metal 3 WebGPU adapter, the full externally scheduled 15-instruction trace completed 24,990,080 controlled swaps (including inverse execution). Both the packed-integer and coordinate implementations reported exact logical and representation-state restoration and zero errors.

| Metric | Packed integer | Aquarius Pass H coordinates |
| --- | ---: | ---: |
| Full round trip | 21.103 s | 46.557 s |
| Active state | 153,784 B | 615,136 B |

The coordinate implementation was about 2.21 times slower and used four times the active state storage in this matched serial experiment. One run per mode; wall time includes host verification and file reads. No physical energy measurement or general-purpose speedup is established.

## Scope

The vertex space is implicit, not independently allocated physical memory. The defining criterion is π − N sin(π/N) < 1/(2 × 10^762); N sin(π/N) is the inscribed regular **2N-gon** area, not the N-gon area. The implemented logical cycle has N vertices. This distinction is preserved to avoid changing the tested modulus.

Logical reversibility is not thermodynamic reversibility. The program is externally scheduled, not autonomous physical particle dynamics. Known arithmetic, Fredkin gates and succinct data structures are building blocks; novelty of the integrated architecture requires further literature review.

## Attribution

[Aquarius](https://github.com/aquariuslab/aquarius) supplies the upstream geometric codecs and controlled-swap functions used in the separate integration experiments. The original project license is pending owner approval. See [third-party attribution](THIRD_PARTY_NOTICES.md). This is a prepublication working snapshot.
