# Feynmangon Phase 14 research series

**Status: experimental, partial checkpoints.** Full-depth 761-layer reversible polynomial contraction has not executed. The implicit dimensionality is a mathematical representation, not physically allocated memory. All executed gate experiments are CPU simulations, not physical reversible hardware.

- [Phase 14A](A/README.md): binomial-moment geometry-compiled contraction, bounded-width/windowed multiplication, archived conventional residue checks and reversible prefixes.
- [Phase 14A.1](A1/README.md): layer-local and in-place reversible contraction, shared integer-history scratch, actual full-precision prefixes and full-depth resource projections.

For a complete import, each directory must include all files listed in its `SHA256SUMS` manifest. Run `sha256sum -c SHA256SUMS` from each checkpoint directory (or `shasum -a 256 -c SHA256SUMS` on macOS). The checkpoint README files describe dependencies, reproduction commands and limitations. Their statements about no public repository changes describe the original experimental runs, prior to publication.

Resume at Phase 14A.2: optimize in-place arithmetic and complete the actual 761-layer lane; do not certify Phase 14A before full-depth gate execution.
