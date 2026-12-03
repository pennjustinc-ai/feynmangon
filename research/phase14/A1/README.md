# Feynmangon Phase 14A.1 — in-place reversible binomial contraction

**Status: partial Phase 14A checkpoint.** Implemented and tested layer-local contraction, shared integer-history scratch, and in-place polynomial contraction. Full-depth conventional nine-lane contraction passed; full-depth reversible contraction has not executed. No public repository changes. All circuits are CPU simulations of Fredkin truth-table operations, not physical hardware. Inherited Phase 14A package: `feynmangon_phase14A_partial.zip`, SHA-256 `96cc40b1206d8a8c64070354a217506aff70db7b0def06e2f634785b3587ea39`. Its complete internal SHA-256 manifest was checked before editing. Its source files were copied to a new directory; original archive unchanged. The archived geometry and baseline/residue digest provenance is described in the predecessor README; `archive_receipt.json` is the copied predecessor conventional result, not a new gate receipt.

## Domain and mathematical specification

Inherited domain: public n,a,b,m,depth,d,w with 0<n<=m<p, a>=0, 0<=b<m, d<=8, private 0<=cut<=m, p=2^w-1, and required binomial denominators invertible modulo p. Actual geometry uses w=1279, d=8. The ordinary public Euclidean schedule is independent of cut. The shifted offset is b+m-cut. Each padded history row is produced by reversible gates using the Phase 13Z recurrence; no host-derived private arithmetic state enters the machine. The output is a clean bitwise XOR oracle (not a modular accumulator) with optional completion flag and guard. With incomplete budgets, the guard leaves output seeds unchanged; unguarded diagnostics expose truncated values. Arbitrary negative integer offsets are outside the inherited domain. Signed modular arithmetic is supported.

For normalized y=floor((ar*x+br)/m), define mixed binomial moments M[r,s]=sum_{0<=x<n} binom(x,r)*binom(y,s). Let h=max(y) for nonempty sequences, zero otherwise. Child threshold is q(t)=floor((m*t+m+ar-1-br)/ar). For s>=1, summing the hockey-stick identity first over x, then over t<h gives

    M[r,s] = binom(n,r+1)*binom(h,s) - child[s-1,r+1].
    M[r,0] = binom(n,r+1).

For a padded empty sequence the child is empty and the relevant moments are zero. For a truncated history the initial deepest child is defined to be zero (diagnostic only).

Restoring public slope A and private offset B gives

    U[r,s] = sum_{v=0}^s sum_{l=0}^{r+s-v} C_l(A,r,s-v)*M[l,v]
    C_l(A,r,t) = sum_{i=0}^l (-1)^(l-i)*binom(l,i)*binom(i,r)*binom(A*i,t)
    F[r,s] = sum_{v=0}^s binom(B,s-v)*U[r,v].

Newton expansion and Vandermonde prove these identities (see Phase 14A). The moment set K={(r,s):s>=1,r>=0,r+s<=d} is invariant under the involution T(r,s)=(s-1,r+1). The normalized transformation on K is therefore an invertible signed permutation plus translation by local binomial products, conditional only on the preserved integer row. In the slope transform, v=s gives exactly M[r,s] because C_l(A,r,0)=1 for l=r and 0 otherwise. All other terms depend on lower s, or on local s=0 moments. The offset transform likewise has identity diagonal and lower-s terms. Applying the non-diagonal additions with s descending leaves every lower-s source intact until no longer needed. Reverse the term ordering and subtract to invert each triangular map; undo normalization by subtracting the binomial products, canonically negating and applying the involution again. Thus the composed row map is a bijection on canonical field moments for every fixed integer row. It can be inverted without retaining the earlier polynomial boundary. This is a structural result, not a claim of scientific priority.

For degree d, only d(d+1)/2 persistent moment words are required. At d=8 that is 36 words or 46,044 logical bits. This is **not** total memory: local binomial DAG, modular scratch, root output scratch, history and outputs remain. Root conversion uses x^j=sum_r r!*S(j,r)*binom(x,r). For restricted sums subtract the shifted-floor root from the archived public baseline modulo p. Root coefficients are reduced modulo p before cyclic Mersenne shifts.

## Implementations and accounting

- `local.cpp`: per-layer DAG, one common local workspace, all required polynomial boundaries retained; compute/copy/uncompute each layer, then clean boundaries in reverse order. `layer_projection.py` supplies public plans. `verify_local.py` independently checks layer gate counts, total gates, memory, outputs, and inverse.
- `local_shared.cpp` and `history_shared.hpp`: same layer-local contraction with one shared history scratch pool. Each history layer retains only n,b,h,next b,B,br; all other scratch is reused. Public divisor and offset constants are loaded with X gates and cleared for each oracle. With the width notation nw,bw,hw,mw,qb,pw,tw from 13Z, per-layer scratch demand is 2*nw+6*pw+max(nw,hw)+3*tw+3*bw+2*qb+2*hw+mw+4. Allocate the maximum over public layers, not their sum. Persistent history per layer is nw+bw+hw+tw+qb+mw. Extra gates per complete history construction and cleanup are 4*sum(2*popcount(m)+popcount(m+ar-1)). The check after each history oracle verifies clean used scratch. `verify_shared.py` independently checks gate and memory counts.
- `inplace.cpp`, `inplace_plan.py`: no per-layer retained polynomial boundaries. A single reusable set of moments is permuted and negated, then updated by bounded products, public slope terms and bounded offset terms. The binomial coefficient DAG is computed and uncomputed per layer; it is re-evaluated for the inverse layer. Canonical negation complements only nonzero words, using a computed and uncomputed zero flag; cost 17*w-4 Fredkin operations per word. Moment swaps cost 3*w each, no implicit host permutation. Public +/-1 coefficients use modular add/subtract directly. The local workspace and modular scratch are checked after each layer. At root, a temporary canonical field word is formed, XORed into the output, and erased; all moments are inverted to zero before history cleanup. The whole XOR oracle is run again to verify complete restoration. The inverse normalization products commute across distinct target words; inverse slope and offset explicitly reverse term order. `verify_inplace.py` independently computes the gate totals per layer and root, and checks allocation formulas, both rails, output seeds, direct summation on complete small cases and independent monomial reference on all cases.
- `project_inplace.py`: full public compile for all nine actual lanes, conventional evaluation of the new in-place dependency schedule, independent monomial comparison, direct archive receipt/digest comparison, analytical resource accounting. No full-depth gate simulation.

Each schedule is determined by public parameters and width bounds; the private cutoff is only loaded as an initial circuit input. The simulator does not choose operations or loop lengths from private values. Fredkin counts include actual gates executed for prefix tests and analytical counts for projections, separately. Logical bits exclude dual-rail duplication, host schedules/metadata, CPU snapshots, physical routing, and error correction. No physical energy or speed claim.

## Executed verification

Each of the three implementations passed 336 small cases per multiplier mode (229 complete, 107 incomplete) and 32 intermediate-precision cases at 17,31,61,127 bits (incomplete diagnostic histories). Total 2,112 gate cases, plus three actual prefix gate tests. The in-place plan also passed 300 conventional tests against independent monomial contraction. Nonzero XOR seeds, all-ones seed, boundary cutoffs and incomplete completion guard are exercised. The cases for each mode/architecture deliberately reuse the same inputs; not 2,112 unique inputs.

| actual experiment | layers | outputs | roundtrip Fredkin gates | logical bits | CPU simulation seconds |
|---|---:|---:|---:|---:|---:|
| local shifted-floor | 2 | 8 | 36,263,357,658 | 702,101 | 60.45 |
| shared-history local, restricted diagnostic | 3 | 8 | 65,256,598,466 | 1,806,304 | 116.285 |
| in-place shared-history, restricted diagnostic | 2 | 8 | 33,027,699,602 | 569,625 | 62.7164 |

All three are actual geometry, w=1279, incomplete, unguarded diagnostic runs. Every output matched the conventional reference including the same zero deepest boundary and (where specified) the public baseline subtraction. The complete input and ancillary state restored exactly after inverse. No actual full-depth polynomial gate execution. Runtime is environment-dependent; the in-place run is not a demonstrated wall-clock speedup over the differently configured local experiment.

## Full-depth analytical projection, not execution

All nine 761-layer in-place conventional evaluations reproduced the 72 archived restricted residues, with independent monomial contraction and archived SHA-256 lane checks; 32.85 s harness runtime (includes compilation and projection). The first lane terminates privately at layer 758, last three layers padded; all nine have complete conventional history. Lane zero projection: 2,497,318 history bits versus 14,278,796 in 13Z; 675,311 polynomial bits including 46,044 persistent moments and reusable scratch. Total 3,182,862 allocated logical bits including outputs and completion flag. Maximum across nine lanes is 3,182,865. Layer-local predecessor polynomial workspace projection 36,989,957 bits, so reduction is 98.17%; versus monolithic Phase 14A DAG plus scratch, over 99.9% polynomial allocation reduction. One lane integer compute/cleanup projected 126,834,203,686 gates; in-place contraction (including restricted output and guard) 4,987,638,021,739; total 5,114,472,225,425 per clean oracle, 10,228,944,450,850 for roundtrip verification. Nine clean oracles total 46,030,250,029,461 (not including final observer tail/dual combinations or raw update/decoding). The prior layer-local projection for contraction alone was 7,413,470,816,504 before root guard; reduction is approximately 32.72%. The monolithic projection was faster in gate count but vastly larger in memory and excluded restricted baseline subtraction. Do not interpret these as end-to-end speedups. At the measured prefix throughput a full-depth roundtrip is hours of CPU simulation, not attempted here. Host compiler memory/time is not logical memory/time.

## Failure disclosure and scope

An exploratory conventional in-place test initially missed the r=d local s=0 binomial term; fixed by allocating N[0..d]. The first in-place gate verification found wrong high-degree outputs in a small-width boundary case because root Stirling coefficients had not been reduced mod p before cyclic shifts. Fixed by reducing each coefficient modulo p. All reported receipts are from the corrected code. A streaming shell launch failed before starting work; restarted normally. No completed simulation timed out. No independently allocated astronomical vector or full reversible raw-field observer was demonstrated. The inherited proof and archived receipts are preserved as separate evidence, not new full-depth gate verification.

## Reproduction

Python 3.10+, C++17, GMP/GMPXX headers/libs; ordinary Python, not -O. Verify original package integrity before running commands (receipts are rewritten with new timings). Build and quick tests:

    sha256sum -c SHA256SUMS
    ./build.sh
    python inplace_plan.py
    python verify_local.py small
    PHASE14_BIT_SERIAL=1 python verify_local.py small
    python verify_local.py medium
    python verify_shared.py small
    PHASE14_BIT_SERIAL=1 python verify_shared.py small
    python verify_shared.py medium
    python verify_inplace.py small
    PHASE14_BIT_SERIAL=1 python verify_inplace.py small
    python verify_inplace.py medium
    python project_inplace.py

Actual-geometry diagnostics (each may take minutes depending on machine):

    python verify_local.py 8 2 0
    python verify_shared.py 8 3 0 baseline
    python verify_inplace.py 8 2 0

The CLI timeout for actual diagnostics is 240 seconds. A full-depth gate simulation is not a routine test and would require increasing that timeout and explicit compute resources; use projections first. `receipt_inplace_projection.json` is the earlier single-lane projection, superseded by `receipt_inplace_nine_lane_projection.json`. `archive_receipt.json` is predecessor evidence only. The archive includes gate receipts, logs, source and integrity hashes, not compiled binaries or temporary inputs.

## Resume checkpoint: Phase 14A.2 — optimize in-place arithmetic and complete actual lane

1. Preserve and use in-place triangular reversible contraction. Investigate cheaper binomial coefficient generation, width-sensitive accumulation (including public constant handling for normalization), small-integer slope transforms, shared multiplication tables and Mersenne carry optimizations. Recompute public resource projections and verify gate accounting.
2. Run matched actual-geometry prefixes with identical restricted output and guard settings, increasing depth on the in-place implementation. Verify a nonzero seed and incomplete guard at full precision. Capture failures and timeouts. Test padding and termination without private-dependent scheduling.
3. Pursue a complete 761-layer actual lane with all eight restricted residues, exact input/ancillary restoration and explicit inverse execution. Provide archive comparison and actual resource receipts; do not label Phase 14A complete before that test succeeds. Then extend to the nine lanes and remaining observer tail/dual combinations, monitored update and recovery as directed.
