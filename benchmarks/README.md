# Experimental receipts

These are the original archived JSON files, transferred with byte-for-byte Git blob checks.

| Receipt | Experiment |
| --- | --- |
| device-increment.json | 35,482 device-side gates, boundary increment and reversal |
| device-smoke.json | 776,748 gates, MOVE/DIST/GEN and reversal |
| device-full.json | 24,990,080 gates, 15-instruction full coordinate program |
| packed.json | Phase 12 matched packed-integer full workload |
| coordinate.json | Phase 12 matched coordinate full workload |
| cpu-full-upstream-gate.json | Upstream Fredkin function, full trace |
| cpu-full-pass-d.json | Upstream Pass D CPU coordinate trace |
| cpu-full-pass-h.json | Upstream Pass H CPU coordinate trace |
| cpu-smoke-pass-d.json | Pass D smoke trace |
| cpu-smoke-pass-h.json | Pass H smoke trace |
| cpu-address-memory.json | Upstream ParticleMemory write/undo experiment |

The five device receipts were supplied by the repository owner and report a non-fallback Apple Metal 3 WebGPU adapter. The full receipts share exact logical hashes with the regenerated reference. Original active-state hashes match restored hashes in each mode. These are experimental receipts, not independently signed hardware attestations.

## Matched comparison

Packed: 21.1028 s, 153784 active bytes. Coordinate: 46.5567 s, 615136 active bytes. Both reported zero errors and 15/15 forward instruction checks. Coordinate mode was approximately 2.21x slower and required 4x active state storage. The timings include host verification and file reads, and active state does not include all device or host allocations. One run per mode; no isolated GPU kernel or energy measurement.

CPU Pass D and Pass H use different profiles and were run concurrently. Do not treat those timings as a controlled comparison with the GPU experiments.

Reproduction: see ../docs/reproduction.md.
