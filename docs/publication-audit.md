# Publication audit — 2026-12-02

## Disposition

Suitable for an exploratory, source-only v0.1.0 pre-release, subject to the owner's approval of public visibility and release publication. This is an internal reproducibility and claims review, not peer review, a comprehensive security audit, a legal opinion, or an independently replicated hardware study.

## Fresh checks

- Exact rational minimality certificate: PASS for N and N−1 under the stated half-angle criterion.
- Independent boundary circuit: 209/209 forward/inverse tests passed; clean work rails restored.
- Full program trace: regenerated 21 gate parts, all 21 SHA-256 hashes and manifest identical to the archived reference. All 15 forward checkpoints passed.
- Fresh execution using the pinned upstream Aquarius Fredkin function: 24,990,080 forward and inverse calls, 15 checkpoints, exact logical-state restoration. No timing claim is inferred from this repeat.
- The full uploaded GPU receipts match the regenerated trace's logical hashes, gate count and checkpoint count.
- Browser laboratory rebuilt from the pinned upstream files and regenerated manifest: exact SHA-256 b40fff87facaa3b8887650f2e8ddecc6d686de3c40b6cde63f507abe08a25e0b. JavaScript syntax check passed.
- GitHub readback: all 17 checked source/integrity files and 11 archived receipts match local originals by Git blob hash.
- A limited credential-pattern check of the 17 source/integrity files detected no matching private-key or common API-token patterns. This does not certify the entire Git history, account settings or absence of every kind of secret.

## Claims review

The specified N is an implicit cyclic address modulus (1,268 bits), not a physically constructed N-sided polygon. The area criterion concerns a 2N-sided inscribed polygon; the bound is absolute error, not guaranteed decimal rounding. The machine implements a finite sparse bank with 12 32-bit payload slots and procedural default values; independent storage at every vertex is not established.

The prototype's gates are logically reversible under the documented preconditions, and the tested initial state is restored. The external instruction schedule and coordinate encode/decode operations are not evidence of autonomous particle dynamics or physical thermodynamic reversibility. No measurement of energy is supplied.

The matched WebGPU receipts report identical results, but coordinate mode took 46.5567 s versus 21.1028 s for packed mode (approximately 2.206 times as long) and used 615,136 versus 153,784 active state bytes (4 times the storage). One run per mode; timings include host overhead, and state bytes exclude other allocations. No general computational advantage, new complexity bound, or claim of scientific priority is established.

## Licensing and distribution

The owner authorized MIT for the original software. LICENSE was committed. The Aquarius source checkout is a separately obtained dependency, pinned by the archive revision and file hashes. The upstream license distinguishes MIT TypeScript/Python and CC BY 4.0 paper/figures/scenes/mathematical data. The exact applicability to upstream WGSL and fixture files is not resolved by this audit. Do not include those files or the combined HTML in a public release until clarified. The original build sources and historical receipts are included, with attribution.

## Remaining limitations

No fresh WebGPU run on independent hardware, no repeated matched timing study, no full extended test suite rerun during this final audit, no independent proof or novelty review, and no comprehensive security or legal review. The principal deterministic trace and certificate were rechecked. The repository's owner should review GitHub commit author metadata and visibility before publication; a public repository exposes its history as well as its current files.
