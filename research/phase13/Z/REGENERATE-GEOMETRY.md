# Reproducing the large geometry schedule receipt

The original 5,885,006-byte `receipt_geometry.json` is a deterministic generated schedule, not an executed-gate receipt. Direct transfer of this large blob failed, so the repository stores its exact inputs, generator and original checksum. During the publication audit, regenerating it locally produced a byte-for-byte identical file. No compiler or gate simulation is required to regenerate this schedule.

From this directory:

```sh
python3 verify.py geometry
sha256sum -c SHA256SUMS
```

Expected SHA-256: `51f185ea7568f61e3e568f8c73cdaef5d56a5734b81eb1f7a6381820bc8489a8`

Original Git blob SHA-1: `461d9ab7df19347ac3e00425614ae0aeef27e67d`

All other original archive files are committed byte-for-byte, including the actual full-depth execution receipt and original manifest. Geometry regeneration calculates projections, not executed gates.
