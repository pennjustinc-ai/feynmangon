# Phase 13O — Accelerated deterministic observation

This is an independent extension of Feynmangon Phase 13N. It retains exactly the same weighted Vandermonde measurement map, finite-field arithmetic, address labeling, block weights, dual gauge and decoding algorithm. All guarantees and restrictions in `PHASE13N.md` apply. No update-derived history or coefficient vector is retained between calls. New: `floor_fast.cpp`, `accelerated.py`, `verify.py`. Inherited `deterministic.py`, `observe.py`, `chart.py`, `roots.cpp` and `floor_reference.cpp` (Phase 13N `floor.cpp`) are the reference. The archived prior receipt is included for context, not counted as new tests.

## Build and reproduce

Requires Python 3.10+, C++17 compiler, GMP development headers and libraries. Run:

```
g++ -O3 -std=c++17 floor_reference.cpp -lgmpxx -lgmp -o floor
g++ -O3 -std=c++17 floor_fast.cpp -lgmpxx -lgmp -o floor_fast
g++ -O3 -std=c++17 roots.cpp -lgmpxx -lgmp -o roots
python verify.py core
python verify.py 123
python verify.py 124
python verify.py full
```

Do not use Python `-O`: the tests use assertions. `receipt.json` combines these four completed runs. The standalone Python fallback is available for the floor evaluator, but benchmarking requires the compiled GMP binaries. No binaries are distributed. The accelerator supports d<=32 (k<=16); higher degrees use the Python reference. Decoder root splitting retains the inherited retry/timeout limits.

## 1. Factorized Euclidean transpose recurrence

Use the notation of Phase 13N. At a Euclidean transposition the old mixed-moment calculation is

    G[i,j] = h^j S_i(n) - sum_{t<j} sum_{ell<=i+1} C(j,t) pol_i[ell] F[t,ell].

The inner contraction is independent of j. Set

    U[i,t] = sum_{ell<=i+1} pol_i[ell] F[t,ell]
    G[i,j] = h^j S_i(n) - sum_{t<j} C(j,t) U[i,t].

All identities hold modulo p. Compute U for 0<=i<d, 0<=t<d-i. Both contractions use O(d^3) field arithmetic per Euclidean layer, replacing the O(d^4) four-index contraction. The affine-restoration stages are already O(d^3). Integer operations for the Euclidean stack and modular arithmetic have separate bit costs. Each independent floor call is O(d^3 log N) field operations for the full-width geometry. The conservative generic raw-update bound decreases from O(k^5 log N) to O(k^4 log N) field operations because there are O(k) regular phases per dual evaluation; this is not a claim about bit-operation complexity. C++ accepts multiple jobs of the same field and degree in one subprocess, and performs initialization once per batch. This is exact factoring, not approximation.

## 2. Public precomputation and coordinate sharing

For a regular block phase v, the restricted power sum used in Phase 13N is

    R_v(J) = S(blocks) + F(blocks,R*ai,v*ai,L) - F(blocks,R*ai,v*ai+L-J,L),

where each F is a vector of d weighted floor sums. The first two terms are independent of the query and of information written to the field. Cache them as public constants. This eliminates one expensive floor call per phase during every generic dual evaluation. Cache the ordinary power sums separately. The `Accelerated` constructor eagerly performs this precomputation, even when later writes could use the batch fast path. At k=4 the main public table has 72 field residues (11,520 bytes at the 160-byte serialization width), the additional ordinary power-sum vector has 8 residues (1,280 bytes), and the mutable sketch has 8 residues (1,280 bytes). In total these three arrays have a nominal packed size of 14,080 bytes, excluding Python object overhead, public scalar parameters, working memory, binaries, and decoding workspace. The main table scales O(k^2); the sketch remains exactly 2k residues. This is a time/public-memory tradeoff, not a reduction of total RAM or a claim of 2k total working registers. Public constants can in principle be shared by observers with identical geometry and budget; the supplied implementation builds them per observer.

For B-orbit coordinates (r,t,c0), the label X=r*K+h*t+c0 is an additive shift by r*K from the r=0 case. Since weights depend only on t, the weighted moment rows obey the binomial translation identity

    v_j(r,t,c0) = sum_{l<=j} C(j,l) (r*K)^(j-l) v_l(0,t,c0).

The same identity holds for eta and psi: their prefix and average definitions are linear and identical on every r orbit. Thus one can evaluate psi at (0,t,c0) and translate all rows to any r. Group a raw update's four signed psi terms by (t,c0), evaluate each distinct group once, and combine their translated rows. For the full modulus q is divisible by g=5. When i mod 5 is not 4, i and i+1 have equal (t,c0), as do i-q and i+1-q. Hence at most two generic evaluations rather than four. At the wrap between r=4 and r=0 this simplification need not hold, so the code groups actual coordinates instead of assuming it. The J=0 prefix is identically zero and needs no floors. No result-dependent cache persists across calls; grouped events are temporary workspace. The public table and binomial translations are compatible with logical reversal by applying negative raw increments.

## 3. Exact structured batch fast path

A raw event batch consists of coordinate increments to y, not a list of synthesis coefficients. The inherited identity, with D_s=1-T^s, is

    D_1 D_q f = T^q D_A D_B delta.

If a raw batch contains exactly the four matching increments w,-w,-w,w at i,i+A,i+B,i+A+B (distinct modulo N), they represent w*D_A D_B delta_i. The same field has a four-atom top-coefficient representation w*T^(-q)D_1 D_q delta_i. The observer can therefore compute the contribution directly with the inexpensive structured-update formula. The `update_raw_batch` API aggregates equal coordinates, greedily removes exact matches, and applies the ordinary dual map to every residual raw event. Both paths implement the same linear map, so arbitrary mixtures, signs, overlaps and orderings are safe; recognition may miss decompositions and is not claimed optimal. Recognized stencils have zero expensive generic dual evaluations. Pattern checking requires access to the complete finite batch and temporarily stores its coordinates; the speedup does not apply to independent unbuffered writes, or arbitrary unknown dense fields. For the recognized pattern the transient four coefficients are inferred algebraically from the raw events, not provided by the caller. This optimization is specific to known algebraic patterns and does not establish a generic measurement acquisition advantage.

## 4. Measured results

Two repeated full-width matched single updates at addresses 123 and 124, k=4, weight 7, produced identical registers to the unchanged Phase 13N reference. Times recorded in `single_123.json` and `single_124.json`, excluding separately timed public-table construction. One is a non-wrap orbit case; the other crosses r=4. Both exact inverse raw increments restored all registers. These are individual measurements on one CPU environment, not a statistical benchmark. The earlier preliminary timing run gave 9.136/1.732 s and 8.978/2.536 s respectively; the final reproducible receipt has the second run.

The full experiment uses the same unsafe-cut four-event stencil as Phase 13N's archived raw benchmark. Phase 13O evaluates all four events sequentially without pattern recognition, then independently passes the same events as a complete batch through the recognized-stencil path. Both snapshots match the structured reference; the serialized sketch alone recovers all four coefficients. Exact inverse batch restores zero. The inherited Phase 13K observer also recovers the same target. `full.json` records setup, separate updates, batch update and decode. The Phase 13N 36.715 s four-event acquisition number is historical; comparison to it is not a newly matched run (the two single-write comparisons are newly matched). The Phase 13K benchmark uses the same current raw batch as sequential updates. Only the decoder time from the shared Phase 13O snapshot is reported. Setup is included separately and must be added for a fresh observer. No gate-level compile or GPU execution performed.

## 5. Verification and limitations

Final verification: 200 signed brute-force floor/restricted cases; 20 large-modulus reference cases; 36 targeted small-cycle dual comparisons (3 cycles, 3 budgets); 9 each individual raw comparisons, undo cases, stencil batches and mixed batches; four full-width single-write checks and five full-width stencil-stream checks, 301 heterogeneous units total. An initial exhaustive sweep using the slower Python reference completed n=170 and n=330 but timed out before finishing n=2690. It was abandoned and not counted in the final receipt; replaced by targeted checks. Mathematical equivalence follows from the exact identities above, not from sampling. The deterministic identifiability guarantee, root solver limits, sparse promise, and monitored-write access model remain as in Phase 13N. No arbitrary pre-existing field acquisition, robustness, physical energy advantage, independent replication, or priority claim. Next: reduce public table memory or share it, investigate more efficient generic dual evaluation, and compile the modular observer into a reversible gate-level program with explicit ancilla and arithmetic resource accounting. Public GitHub v0.1.0 is unchanged.
