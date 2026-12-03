# Reproduction guide

## Requirements

Python 3.10+ (standard library), little-endian host, optional C compiler for accelerated gate simulation. Node 22.16+ for Aquarius CPU tests, and a WebGPU-capable browser for device tests. No npm or Python packages required for the included source.

Run Python without -O; assert statements are part of the verification.

## 1. Mathematical and basic circuit checks

From the repository root:

```sh
cd circuits
python phase1.py
python certify_area.py
```

Expected: 209 boundary forward/inverse cases; 1,268 bits; 5,074 rails; 17,741 controlled swaps per step. Exact rational certificate passes.

## 2. Generate the trace and verify the full program

```sh
cc -O3 -shared -fPIC runner.c -o runner.so
python export_trace.py --profile smoke --output trace_smoke
python export_trace.py --profile full --output trace_full
```

Full trace: 21 parts, 12,495,040 forward gates, 1,230,260 rails, 15 instruction checkpoints. The exporter checks every forward instruction against a direct mathematical reference and checks the scratch rails. Optional extended suite: python verify.py. Other phase scripts exercise their individual operations; they generate receipts and, for earlier phases, netlists in their working directory.

The full trace's manifest SHA-256 must be:

    ff5e8de12af0fbbe820011047570a8581470318b17f2b7e6a00a6139cf27f212

Initial state:

    6382b37ce851a0cf99f9a8924659a5e3f12f39b3ea7c13f9f8a8bebb706540c2

Forward state:

    e42179a738722e2c91d4a94876c4cc99ba4629cb1bcd27848cda8472e1364bd2

The inverse must recover the original state exactly.

## 3. Aquarius CPU execution

Separately obtain the tested Aquarius checkout at revision bfe8082066f6aed714e7715eb95d3127c5ddd4fe. From the repository root (use an absolute path for AQUARIUS):

```sh
AQUARIUS=/path/to/aquarius-main
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_smoke upstream-gate "$AQUARIUS"
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_smoke pass-d "$AQUARIUS"
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_smoke pass-h "$AQUARIUS"
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_full upstream-gate "$AQUARIUS"
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_full pass-d "$AQUARIUS"
node --experimental-strip-types aquarius-integration/run_trace.mjs circuits/trace_full pass-h "$AQUARIUS"
node --experimental-strip-types aquarius-integration/address_memory.mjs "$AQUARIUS"
```

The CPU coordinate runner retains coordinate state between gates, temporarily decodes words, calls the upstream Fredkin function, and re-encodes and verifies changed words. Pass H CPU uses the vessel-enabled profile; the WebGPU implementation does not. The native ParticleMemory test verifies logical write/undo and accounting, not restoration of allocation metadata or internal counters. Historical CPU codec runs overlapped, so their timing is not a controlled comparison.

## 4. Matched WebGPU benchmark

From the root:

```sh
python webgpu/build.py --aquarius "$AQUARIUS" --trace circuits/trace_full
```

For local reproduction only, obtain the upstream checkout separately; do not redistribute the generated combined HTML or upstream fixtures until the applicable licenses are confirmed. The build requires four exact upstream files; their SHA-256 values are in webgpu/build.py. It removes the original shader entry points and state-buffer bindings, adds the project's serial adapter, and embeds the fixture tables, pinned full-trace manifest and host code. It fails if the output is not byte-identical to the tested Phase 12 laboratory.

Expected HTML SHA-256:

    b40fff87facaa3b8887650f2e8ddecc6d686de3c40b6cde63f507abe08a25e0b

Open feynmangon_matched_benchmark.html in a current WebGPU-capable browser. If local files are blocked, serve the generated page through a trusted local secure context. Select the trace_full folder. Run the packed mode and save its JSON receipt; run coordinate mode and save its receipt. For a better performance study, alternate and repeat each mode at least three times. Record hardware, browser version, power/thermal conditions and all failures. The published historical measurement is one run per mode, not a statistically characterized hardware benchmark.

The custom device interpreter processes 256 gates sequentially per dispatch and batches up to 32 dispatches. The CPU streams and hashes trace parts, verifies intermediate states, and measures wall time. The GPU performs controlled swaps, with transient coordinate decoding/re-encoding in the coordinate mode. This is not autonomous particle motion.

## 5. Evidence and reproducibility

The original device and CPU receipts are in benchmarks/. The import audit regenerated the exact full manifest, verified all 21 binary part hashes, independently reran all 24,990,080 upstream gate calls including reversal, and reproduced the tested HTML byte-for-byte. See import-audit.md. The device run itself was performed on the owner's hardware; CPU verification does not independently attest the hardware event.
