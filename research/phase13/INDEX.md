# Feynmangon research index — Phases 13A–J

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

## Reproducibility

Run `python verify.py` (without -O) inside a copy of each phase directory. Verifiers regenerate receipt.json; do not overwrite the archived original when checking its integrity. From this directory run `sha256sum -c SHA256SUMS` for the original A–F supplement and `sha256sum -c SHA256SUMS-G-J` for the new G–J files. A–F publication audit: A/B/D/E passed, C/F timed out. Fresh G/H/I/J reruns all passed. These are internal checks, not independent replication.

The new algorithms are CPU-based and do not modify the earlier reversible GPU implementation. See [release notes](../../docs/release-v0.3.0.md) for scope and limitations.
