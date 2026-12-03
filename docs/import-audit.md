# Source import audit

The December 2, 2026 private repository import transferred the original Phase 9 circuit/runtime and Aquarius runner sources, and the Phase 12 browser host and custom adapter. Git blob hashes were compared against local archived originals before committing.

Fresh checks in the execution environment (Python 3.13.5, Node 22.16.0, C compiler):
- Boundary increment: 209 forward/inverse checks passed.
- Exact rational minimality certificate: passed.
- Full trace export: 15 forward checkpoints passed, 21 parts, 12,495,040 forward gates, 1,230,260 rails.
- Full generated manifest matched the original Phase 9 manifest byte-for-byte, and all 21 generated gate-part SHA-256 values matched.
- Upstream Aquarius gate module: 24,990,080 gate calls, 15 checkpoints, exact initial logical-state recovery. Fresh CPU round trip 1,441.156457 ms (not a matched performance comparison).
- All three uploaded full-program GPU receipts (Phase 11, Phase 12 packed and Phase 12 coordinate) match the reference logical hashes and gate count.
- Reconstructed Phase 12 browser laboratory: byte-identical to the tested HTML, SHA-256 b40fff87facaa3b8887650f2e8ddecc6d686de3c40b6cde63f507abe08a25e0b.
- Browser host JavaScript syntax check passed.
- Eleven archived original CPU/device receipts were imported with exact Git blob hash checks.

The audit did not rerun the hardware WebGPU experiment on the owner's device or test new GPU architectures. The earlier numerical timings are historical observations, not new GPU measurements. Upstream files and generated binary traces are intentionally not bundled; build instructions reproduce the principal tested workload. Earlier phase-specific archives and duplicate generated artifacts are not all mirrored in this repository.
