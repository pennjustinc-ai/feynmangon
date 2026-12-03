# Feynmangon Phase 13J — Algebraic recovery and modular measurement

Research extension of v0.1.0. Python 3.10+ standard library only. Run `python verify.py` without `-O` to regenerate `receipt.json`. Inherited source: `phase1.py`, `spectral.py`, `synthesis.py`, `optimal.py`, `recovery.py` from 13I. New: `moments.py`, `verify.py`. No hardware test or scientific priority claim.

## 1. Model and inherited identity

The full even modulus N is in phase1.py (1268 bits). Let T be forward cyclic shift, q=2^1236, m=floor(N/(2q)), A=mq, B=1-(m+1)q, f(i)=floor(D(i,0)/q). The top-scale identity is

    (1-T)(1-T^q) f = T^q (1-T^A)(1-T^B) delta.

For y=f*c with unknown rational c supported on at most k coordinates, h=(1-T)(1-T^q)y has s<=4k nonzero entries. The inherited sparse integration theorem (Phase 13I) reconstructs c from h under 4k<L=N/1280, since gcd(N,A)=1280 and gcd(N,B)=5. This is a promised exact model, not a test of arbitrary off-model input. No dense vector is allocated in full-width recovery.

## 2. Exact support moments

For j>=0, S_j=sum_{x:h(x)!=0} x^j, interpreting x^0=1 including x=0. S_0=s. For P(X)=prod_x(X-x)=X^s+a_1 X^(s-1)+...+a_s with a_0=1, Newton's identities give j*a_j=-sum_{i=1}^j a_(j-i) S_i. Thus S_0,...,S_s determines the monic polynomial. Its distinct integer roots are exactly the support of h. At each root, four raw y point values give the signed rational h(x). Inherited sparse integration completes recovery. The fixed bound is s+1<=4k+1 moment queries and 4s<=16k point queries. Support moments are nonlinear in y: this is strictly a stronger aggregate interface, not an algorithm that derives them from point samples alone.

To extract roots without enumerating [0,N), select a prime p>=257 with p>=s such that the polynomial has s distinct roots modulo p. Existence: only primes dividing a nonzero difference of two integer roots can cause a collision; the product of differences is nonzero. The implementation enumerates primes and tests all residues mod each candidate p, not all N addresses. Once p separates roots, each is simple. Newton-Hensel iteration x' = x-P(x)/P'(x) mod M^2 lifts a root mod M=p^e to a root mod M^2, since P' is invertible. Once M>=N, the unique representative in [0,N) is the original root; exact integer polynomial evaluation checks each root. Prime-search work is data dependent; no constant-time root-solving claim. A finite guard exceeding the number of possible bad primes is used for promised inputs: each bad prime >=257 contributes >8 bits to the product of pairwise differences, whose bit length is <=s(s-1)log2(N)/2 rounded up. Off-model rejection is partial, not exhaustive.

Payload: S_j<=s(N-1)^j, so the integer response bit budget grows O(s^2 log N+s log s), excluding point values and metadata. Counting scalar queries alone conceals this cost.

## 3. Modular support moments

Use S_j mod p for j=1..s to screen p>s. Newton identities are valid modulo p because j is invertible. After selecting a separating prime, choose M=p^e>=N with e minimal. Query S_j mod M, j=1..s. The same identities apply because p>s. They recover all coefficients of P mod M without first constructing the enormous integer moments or coefficients. Lift the simple roots to precision M by doubling the exponent (capping the final lift at e), using the recovered polynomial coefficients modulo each current precision. Each distinct root mod p has precisely one lift mod M, and the promised true integer root belongs to [0,N). Finish with 4s raw point queries and sparse integration. Empty support returns zero under the promise.

If a primes are tested, at most 1+(a+1)s moment responses (one count, a screenings and one high-precision batch) and 4s points suffice. If M=p the final batch is reused. The response payload is at most bitlen(s) + s sum_{screened p} bitlen(p) + s bitlen(M) (count at least one bit). Since log2(M)<log2(N)+log2(p), the high-precision batch alone is O(s(log N+log p)) bits. This is a conditional linear-in-s payload for bounded prime screening, not a uniform O(k) bound on the total number of queries: adversarial roots may collide modulo many primes. Fixed prime screening can be improved but is not solved here. The exact integer route retains the universal O(k) query guarantee.

## 4. Signed linear moments — no point observations

Instead of nonlinear support counting, define m_j=sum_x h(x)x^j. For a support of s distinct positions with nonzero rational weights, the sequence obeys the recurrence with annihilator P above. Its minimal recurrence order is s: the s-by-s Hankel matrix H_{ij}=m_{i+j}, 0<=i,j<s factors V diag(h(x)) V^T, where V is an invertible Vandermonde matrix. Thus det H !=0 even with arbitrary signs. The recurrence is unique from 2s moments; with unknown s<=4k, 8k moments suffice by exact rational Berlekamp-Massey. Recover integer roots as in section 2. For each root x, the Lagrange polynomial L_x(X)=P(X)/((X-x)P'(x)) is one at x and zero at other roots. The signed weight is sum_j [X^j]L_x(X) m_j. Verify all provided moments, then integrate. No point queries needed. For k=0 no measurements are needed under the promise. This is the classical Prony/linear recurrence recovery idea, adapted to the inherited geometric stencil.

The signed moments are also linear in the original field y, since cyclic reindexing gives

    m_j = sum_{i=0}^{N-1} y(i) [i^j - ((i+1) mod N)^j
                   - ((i+q) mod N)^j + ((i+q+1) mod N)^j].

This does not show how to acquire those measurements efficiently from an unknown raw field. It does specify the exact measurement weights. The rational solver is not optimized; full-width signed tests are limited to k<=2, with larger small-cycle tests. Unbounded rational weight bit sizes preclude a uniform finite payload bound in terms of k,N alone. Noise robustness is not addressed.

## 5. Verification and timing

The dense reference observer constructs actual y by enumeration on eight small cycles and computes the filtered field from raw point values. It independently verifies all three algebraic decoders. Full-width synthetic observer is initialized from a hidden sparse coefficient descriptor; it precomputes h via the stencil identity and a regional-energy prefix table. Recovery receives callbacks and the sparsity budget only, not the descriptor. The modular observer computes powers modulo the requested modulus directly; the integer observer computes exact powers. Benchmarks include moment acquisition from this already precomputed h and reconstruction, exclude observer construction, and do not measure acquiring unknown raw-field moments. Regional and algebraic routes use matched inputs, randomized method order, five trials per budget. Cases include random, adjacent, stencil-overlapping and adversarially congruent coefficients, signed rational weights, cancellations and zero input. Payload excludes point values, requests and protocol framing; integer values use unsigned bit lengths (minimum one), modular values use a fixed bit width per modulus. No raw data acquisition is benchmarked. See receipt.json for counts, timings and all trials. Counts mix coordinate checks and trials, not independent experiments.

## 6. Prior art and scope

- Newton identities: https://graphsearch.epfl.ch/en/concept/2468892
- Newton-Hensel lifting: https://flintlib.org/doc/algorithms/p-adic/hensel-lifting.html
- Classical sparse interpolation via moments / Prony and Berlekamp-Massey are established techniques. The specialization to the exact Feynmangon difference identity and matched experiments is this phase's contribution; novelty in the literature is not established.

The public GitHub release remains unchanged. Open: efficient aggregate acquisition independent of a known sparse descriptor; robust/noisy recovery; multiscale decoding; improved prime selection and bounded-payload linear signed measurements; dense-residual absolute extraction and all-eight-scale optimal synthesis from earlier phases.
