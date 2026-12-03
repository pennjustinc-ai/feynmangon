# Matched WebGPU comparison

Two user-supplied receipts from the same Apple Metal 3 adapter, using the same externally scheduled Fredkin trace (24,990,080 calls, 15 forward checkpoints). Both modes reported PASS and matched initial, forward and restored logical hashes.

- packed.json: packed integer reference representation.
- coordinate.json: Aquarius Pass H three-coordinate profile, custom serial adapter.

Packed: 21.1028 s, 153784 active bytes.
Coordinate: 46.5567 s, 615136 active bytes.
The coordinate representation was slower and consumed more active state memory in this workload. These are single-run wall times including host verification/file reads. No claim of GPU kernel-only speed, general-purpose advantage, physical energy, or thermodynamic reversibility.

The full trace generator and browser laboratory are in the separate staging package pending repository import. These receipts are evidence of reported execution, not independent attestation.
