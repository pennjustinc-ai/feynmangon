# Feynmangon Phase 13M — Exact finite-field observation by lattice-reduced charts

Research extension of v0.1.0, not yet merged into GitHub. Reproduces the inherited 1268-bit modulus in `observe.py` from the published `circuits/phase1.py`. Standard-library Python 3.10+ and C++ with GMP development libraries. Build and run:

```
g++ -O3 roots.cpp -lgmpxx -lgmp -o roots
python verify.py
sha256sum -c SHA256SUMS
```

Use Python without `-O`; assertions in the inherited decoder check the promised model. The receipt and log record a completed run; re-running changes timing fields in the receipt, so compare the archived hashes before re-running or regenerate the receipt in a separate directory. `observe.py` and `roots.cpp` are unchanged Phase 13K source dependencies. New files are `chart.py`, `verify.py`. The executable is not distributed. `receipt.json` records the exact public multiplier, signed shifts, modulus, bound numerator (`bad_width`), checks and timings. No GPU is necessary.

## 1. Model and inherited difference identity

Let N be the original even 382-digit modulus, q=2^1236, m=floor(N/(2q))<2^32, A=mq, B=1-(m+1)q, and f the coarsest distance-window generator. All shifts act cyclically, T^s x(i)=x(i-s). The Phase 13E/H identity is

    (1-T)(1-T^q) f = T^q(1-T^A)(1-T^B) delta.

Assume y=f*c at the time of decoding, with at most k nonzero bounded integer coefficients c(i), each magnitude <=C<p/2, and 2k+1<p. Work over the exact prime p=2^1279-1>N, whose primality is checked by Lucas-Lehmer. Rational coefficients can be handled after a known common-denominator integer scaling within the same bound, not arbitrary rationals. The field is initialized at zero (or from the correct observation state) and changes are all observed. Intermediate coefficient sparsity need not hold. The final model is a promise; the implementation is not an off-model certifier. An arbitrary pre-existing unknown field remains outside the acquisition model.

The filtered field g=T^(-q)(1-T)(1-T^q)y equals D_A D_B c. Its ordinary moments have up to 4k atoms. Phase 13K therefore maintained 8k residues. Here we avoid reconstructing g entirely.

## 2. Coordinate permutation by exact lattice reduction

Use an integer multiplier u with gcd(u,N)=1 and an offset b0, defining the address bijection x(i)=(u*i+b0) mod N. This is a coordinate relabeling, not a claim of preserving geodesic distances. Write alpha=centered(u*A mod N), beta=centered(u*B mod N), using representatives in [-N/2,N/2). The four stencil shifts become 0,alpha,beta,alpha+beta modulo N. We seek nonzero shifts with width W=|alpha|+|beta| much smaller than N.

The lattice with row basis (1,A,B), (0,N,0), (0,0,N) contains triples (u,u*A+v*N,u*B+w*N). Implement exact rational 3D LLL reduction (delta=3/4), then search linear combinations of the reduced basis with each coefficient in [-5,5]. Filter for invertible multipliers; minimize the sum of absolute centered shift residues among this finite search. This is a heuristic search for a useful certificate, not proof of a globally optimal multiplier or a general width guarantee for every modulus. No factorization of N is needed. For the actual modulus the algorithm takes 271 LLL iterations and finds a valid multiplier with W/N approximately 7.399996139470709e-187. All congruences, the gcd and 10^186 W<N<10^187 W are checked with exact integers. The exact numbers are in receipt.json; the decimal probability is rounded for exposition.

## 3. The no-wrap chart theorem

A base address i is safe if

    -min(0,alpha)-min(0,beta) <= x(i) < N-max(0,alpha)-max(0,beta).

This is precisely the condition that all four x(i)+s, for s=0,alpha,beta,alpha+beta, lie in [0,N). Exactly W of the N possible offsets make a fixed address unsafe. Thus for a uniformly random offset independent of the fixed final support, the union bound gives Pr(any unsafe coefficient) <= min(1,k W/N). At k=12 this is approximately 8.87999536736485e-186. This is a rigorous cut-failure bound (conditional decoding theorem), not a measured probability or a bound on implementation defects/root-solver runtime. A support selected after learning the offset can force a bad chart. No independence between different support locations is needed. The fixed full-width tests use reproducible pseudorandom seeds, not a claim of statistical validation of this tiny bound; default live offset uses `secrets.randbelow`.

Store exactly 2k residues R_j=sum_i g(i) x(i)^j mod p, for j=2,...,2k+1 (the index is j, not j-2). For each safe coefficient address, its four contributions give

    H_j(X)=X^j-(X+alpha)^j-(X+beta)^j+(X+alpha+beta)^j.

This is a polynomial of degree j-2 with coefficient j(j-1)alpha beta on X^(j-2). All higher-degree terms cancel. For 2<=j<=2k+1<p the leading factor is invertible mod p, since alpha,beta are nonzero and their absolute values <p. If every coefficient is safe, R_j=sum_i c(i)H_j(x(i)). Let S_r=sum_i c(i)x(i)^r. Then

    R_j = sum_{r=0}^{j-2} binom(j,r) [(alpha+beta)^(j-r)-alpha^(j-r)-beta^(j-r)] S_r.

Triangular substitution obtains S_0,...,S_(2k-1) in O(k^2) field operations after powers are prepared. These are exactly the conventional signed sparse moments of the transformed coefficient addresses. For distinct x in [0,N), the Vandermonde argument establishes uniqueness from the first 2k moments among k-sparse field vectors: subtract two candidates; at most 2k nodes remain, and the first s equations form an invertible s-by-s Vandermonde matrix. Berlekamp-Massey constructs a locator of degree at most k, factor it, recover weights by Lagrange interpolation, and map the addresses back by i=u^(-1)*(x-b0) mod N. Convert signed field residues to integers within the given bound. The inherited GMP root solver uses pseudorandom finite-field splitting with a retry cap; it verifies roots and moments but can reject even promised input on a splitting failure or timeout. Exact algebraic identifiability is not a guarantee of every implementation invocation terminating successfully. No transcendental arithmetic or discrete logarithm is used. A reconstructed candidate is checked against the actual sketch and the safety predicate. On an unsafe true input these checks do not guarantee correctness; a wrong safe candidate could have the same sketch. The forced-cut example rejects and proves that the triangular moment relation is not universal. The two-register-per-coefficient target is thus achieved conditionally and with high probability for fixed independent input, not as an unconditional deterministic architecture.

## 4. Streaming acquisition and resources

A structured field write y+=w*T^a f adds four impulses to g, at a,a+A,a+B,a+A+B with signs +,-,-,+. A raw point change y(i)+=w adds four impulses to g at i-q,i+1-q,i,i+1 with the same signs. Either interface updates the 2k registers by power multiplication and addition, O(k) field operations and a fixed number of address permutations per event. Raw interface receives only a raw address and value, no coefficient descriptor. The update identity holds even on unsafe charts; only moment inversion requires safety. Integer modular updates undo exactly, independent of order. No claim of thermodynamic or gate-level reversibility. For a dense field change expressed only as individual raw writes, there may be N events; we have not compressed the acquisition cost of such a stream. For a single unknown existing field with point-only access, the inherited worst-case lower bound still applies.

The observer retains 2k residues, a fixed public multiplier/geometry and the chosen offset, no coefficient list or history. Packed byte-aligned state is 320k bytes, compared with 1280k bytes in 13K geometric mode; direct conventional sketch also uses 320k bytes, but requires coefficient updates. The public offset needs an additional 1268 bits if not externally supplied. The table counts measurement residues only, not program constants, public configuration, root-solver workspace or communication framing. At k=4: 1280 bytes (1.25 KiB); k=12: 3840 bytes (3.75 KiB). At fixed degree the field operation cost still depends on 1279-bit arithmetic. The explicit triangular conversion adds O(k^2) operations before classical sparse interpolation. Compared with 13K the locator degree is reduced from at most 4k to at most k. No claim of minimal measurement count for all possible models is made.

## 5. Deterministic fallback (more storage)

If (2k+1)W<=N, choose 2k+1 offsets separated by W: b_j=b_0+jW mod N. Their unsafe sets are disjoint because the unsafe x residues form one circular arc of length W, and the common invertible multiplier maps these shifted arcs bijectively. Each support address can spoil at most one chart; at most k charts are unsafe, leaving at least k+1 good charts. With complete exact algebraic decoders, take the strict majority of the recovered vectors; it must be the true vector, even if unsafe charts return spurious candidates. This is deterministic and requires 2k(2k+1) field registers, so it is not the desired small-state worst-case solution and can be larger than the original 8k implementation. A practical root solver failure may prevent a majority. Four explicit adversarial small-cycle tests force k bad charts and recover by majority. No full-width deterministic-majority timing is claimed.

## 6. Results and reproducibility

The suite completed 736 heterogeneous verification units: prime and lattice certificates (2), 20 exhaustive small-cycle cut counts, 210 independently enumerated raw/structured register equalities, 210 small triangular moment equalities, 45 small raw-stream recoveries, 36 exact undo checks, 162 full-width triangular equalities, 18 chart and 18 direct matched full-width recoveries (including zero budget), three chart and three inherited 13K full-width raw stencil decodes, one forced-cut counterexample, four disjoint-cut checks, and four deterministic majority recoveries. The raw full-width input is a genuine synthetic four-point field written only via point-update calls; its coefficient vector is a known four-translate stencil used for verification, not provided to the observer. General dense raw input is enumerated only on small analogues. All tested good charts recover exactly, including adjacent addresses and stencil collisions. The forced unsuitable chart is explicitly rejected. The receipt status is PASS_CONDITIONAL, not a universal recovery certificate.

Timings are illustrative medians of three trials per budget and include subprocess launch for root factoring when used. Matched structured trials include canceled updates and use identical coefficient streams; offset setup is separate. Chart decoding includes triangular conversion and candidate check. Full-width raw stencil comparison is matched against 13K's geometric observer on the same four raw writes. CPU only. Exact proof rather than experiment supplies the bound for arbitrary fixed independent sparse support. The comparison does not claim a general hardware speedup or acquisition from unobserved fields.

Related established methods: LLL lattice basis reduction (Lenstra, Lenstra and Lovasz, 1982; see https://arxiv.org/abs/2410.22196), finite differences, finite-field Prony/sparse interpolation, Berlekamp-Massey and finite-field polynomial factoring. The project-specific result is the reduction of stencil shifts for the inherited modulus, the conditional triangular transformation and the fixed-width streamed implementation. Mathematical priority has not been assessed. No new gate-level compilation, GPU experiment, independent replication, physical energy measurement, or universal compression claim.

Next: seek deterministic near-2k storage without a support-independent random-cut assumption. Consider a small number of additional wrap-sensitive syndromes, adaptive/redundant chart design, and adversarial support tests. Compare the overhead to 13K and direct sparse recovery. Continue to distinguish access models and include measurement acquisition, decoder workspace and actual bit costs.
