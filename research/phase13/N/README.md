# Phase 13N — Deterministic minimal finite-field observation

Research extension of Feynmangon v0.1.0, not pushed to the public repository. Inherited `observe.py`, `roots.cpp` and `chart.py` from Phase 13M. New `deterministic.py` (reference implementation and optional accelerated floor sums), `floor.cpp`, `verify.py` and `raw_verify.py`. Python 3.10+ and a C++17 compiler with GMP development headers/libraries are needed for the reported full-width verification. Build from this directory:

```
g++ -O3 -std=c++17 roots.cpp -lgmpxx -lgmp -o roots
g++ -O3 -std=c++17 floor.cpp -lgmpxx -lgmp -o floor
python verify.py
python raw_verify.py
python combine.py
```

Do not run Python with `-O`, since the verification suite uses assertions. Python reference weighted-floor arithmetic is available without `floor`; the inherited root solver is still required for locator degree >1. The accelerator is used for modulus bit length >64 and degree <=32; larger degrees use the Python reference. The verification suite is not a hardware benchmark. `receipt.json` includes both stages; no full N-vector is allocated. Dense enumeration is limited to small reference cycles.

## 1. Setting and goal

N is the exact inherited modulus (1268 bits); p=2^1279-1 is prime (Lucas-Lehmer test rechecked). Work over F_p; all field operations are modular. Let T be cyclic forward shift, D_s=1-T^s, q=2^1236, m=floor(N/(2q))=1358499695, f(i)=floor(D(i,0)/q), A=mq, B=1-(m+1)q. No word wrap in f because m<2^32. The prior jump identity is

    D_1 D_q f = T^q D_A D_B delta.

Given y=f*c, define g=T^(-q) D_1 D_q y=D_A D_B c. Phase 13K keeps 8k moments of g (at most 4k atoms), while 13M keeps 2k moments but needs a support-independent safe coordinate cut. Here we construct exactly 2k linear syndromes of y with no cut. The promise is at most k nonzero coefficients in F_p, a correctly initialized observer, and a feasible block size described below. For signed integer recovery require each final coefficient in [-bound,bound], bound<p/2. Rational weights may first be scaled by a known denominator, if the scaled values fit the bound; rational recovery is not directly implemented. The theorem is about a monitored field, not acquisition from arbitrary existing point-access-only data.

## 2. Orbit coordinates and weighted moments

Set g0=gcd(N,B)=5, K=N/g0, h=gcd(N,A)/g0=256, L=K/h=N/1280. Each address uniquely equals i=r+B*j mod N, 0<=r<g0, 0<=j<K. Write j=h*t+c0, 0<=t<L, 0<=c0<h. Under B shift, j advances by one modulo K. Under A shift, c0 and r are unchanged and t advances by a0=((A/g0)*(B/g0)^(-1) mod K)/h modulo L, with gcd(a0,L)=1. All divisions are integer; modular inverses exist by the gcds. Label each address by X(i)=r*K+j, a bijection [0,N) -> [0,N), hence distinct in F_p.

Set d=2k, R=d+1. Require L>=R and 2R-1<p. Partition [0,L) into regular blocks of length R and one last block of length R through 2R-1 (combine a short remainder with the preceding block). At t=block_start+v in a block of length ell, set

    w(t)=(-1)^v binom(ell-1,v).

Every weight is nonzero in F_p: factorial arguments are <p. For moment row j=0,...,d-1, define v_j(i)=w(t)*X(i)^j. For fixed r,c0 and each block of t, this is the finite difference of order ell-1 of a polynomial in t of degree <=j<ell-1. Its sum over the block is zero, also over the whole A-orbit. Thus E_A v_j=0, where E_A averages along A-orbits. The B-orbit is a union of these A-orbits, so E_B v_j=0 as well. All orbit lengths are <p; averages are defined modulo p. This construction works on the whole cycle, including every possible block boundary; no probabilistic address separation or numerical precision premise.

The desired sketch is S_j=sum_i c(i)*v_j(i). It is exactly the ordinary 2k signed moments of the k-sparse vector whose nodes are X(i) and weights c(i)*w(t). Distinct nodes, nonzero weights and Vandermonde independence prove exact uniqueness: if two k-sparse vectors produce the same sketch, their difference has at most 2k nonzero entries, and its first s moments form an invertible s-by-s Vandermonde system, s being that difference support. Recover with the inherited finite-field Berlekamp-Massey, root splitting and Lagrange weight reconstruction, then invert the coordinate bijection and divide by w(t). No discrete logarithm is used. Root splitting is the inherited pseudorandom capped algorithm; finite-field identifiability is deterministic, but the practical decoder can reject or time out. The theorem does not assert deterministic polynomial-time polynomial factorization. A certificate checks decoded moments; under the sparsity promise, there cannot be a wrong valid sparse candidate.

Minimality for the linear full-alphabet model: any linear map from F_p^N to F_p^m0 with m0<2k (and N>=2k) has some nonzero kernel vector supported on at most m0+1<=2k positions, by dependence of any m0+1 columns. Partition that support into two sets of size <=k to express it as the difference of two distinct k-sparse vectors. Consequently 2k field registers are necessary and sufficient for universal linear sparse identifiability over F_p. This lower bound is not established for a narrower bounded integer alphabet or nonlinear observers.

## 3. Dual weights and raw observation

Define D_s^* psi(i)=psi(i)-psi(i+s) (adjoint under the sum pairing). We construct psi_j with D_A^* D_B^* psi_j=v_j. For fixed r, define eta_j(r,j0)=-sum_{z=0}^{j0-1} v_j(r+B*z). Then D_B^* eta_j=v_j, including wrap, because the B-orbit sum is zero. In B coordinates j0=h*t+c0, all blocks before t sum to zero (within each c0), hence eta can be computed from at most 2R-1 t values in the current block, summing over c0 with ordinary power sums, not enumerating h or L.

Let i0 be the address at t=0 with same r,c0, J=t*a0^(-1) mod L, and mu_j=(sum_{l=0}^{L-1} eta_j(i0+l*A))/L. Define

    psi_j(i)=J*mu_j-sum_{l=0}^{J-1} eta_j(i0+l*A).

Then D_A^* psi_j=eta_j-E_A eta_j, including cyclic wrap. Since A and B shifts commute, D_B^* E_A eta_j=E_A v_j=0. It follows that D_B^* D_A^* psi_j=v_j everywhere. In particular,

    sum_i g(i)*psi_j(i)=sum_i c(i)*v_j(i)=S_j.

A raw point update y(i)+=delta changes g at i-q, i+1-q, i, i+1 with weights +delta,-delta,-delta,+delta. Therefore its measurement update is delta times the sum of the corresponding four signed psi_j vectors. It needs only i and delta, not c, and is valid even for an intermediate off-model field. The final recovery theorem assumes the field is in the promised model. A structured coefficient update uses the equivalent cheaper v_j(i) directly. Each observer maintains 2k residues and fixed public geometry/budget, no write log or coefficient list. The sketch is exact and reversible at the logical register level: for given update inputs the inverse is subtraction of the same residue vector. We have not synthesized a cleaned-ancilla Fredkin circuit or proved thermodynamic reversibility. Workspace for arithmetic and decoding is separate and must not be confused with the measurement state.

## 4. Efficient evaluation of dual weights without scanning an orbit

It remains to evaluate the prefix along A without L operations. In a regular block write t=R*z+v, 0<=v<R and 0<=z<blocks. For fixed r,c0,v, the B-prefix eta_j is a polynomial in z of degree <=j. Its coefficients follow by translating all labels in the first block by h*R*z and expanding by the binomial theorem (all completed blocks cancel). A coordinate t belongs to the first J points of the A-orbit iff (a0^(-1)*t mod L)<J. The regular block prefix thus reduces to sums of z^l for z in [0,blocks) satisfying (a*z+b) mod L < J, with a=R*a0^(-1), b=v*a0^(-1). The last block has at most 2R-1 entries and is summed explicitly.

For 0<=cut<=m, the membership indicator is

    1 - floor((a*z+b+m-cut)/m) + floor((a*z+b)/m).

Hence the weighted restricted power sums reduce to ordinary power sums and weighted floor sums. The reference algorithm computes mixed moments F_(i,j)=sum_{x=0}^{n-1} x^i floor((a*x+b)/m)^j up to total degree d. First divide a=A*m+a', b=B*m+b' with 0<=a',b'<m, using Euclidean floor division even for negative inputs. Compute reduced moments then restore the affine A*x+B by binomial expansion. For reduced parameters and h0=floor((a'*(n-1)+b')/m) (zero for n=0), set t_u=ceil((m*u-b')/a') for u=1..h0. Transpose the staircase:

    F_(i,j)=h0^j S_i(n) - sum_{u=1}^{h0} [u^j-(u-1)^j] S_i(t_u),  j>=1,
    S_i(n)=sum_{x=0}^{n-1} x^i.

The second term is a polynomial in u-1 and t_u of total degree <=i+j, since S_i has degree i+1. Its moments use the smaller modulus a', parameters (h0,m,m-b'+a'-1,a'), because t_u=floor((m*(u-1)+m-b'+a'-1)/a'). Stop when h0=0. The modulus decreases by Euclidean recursion, O(log N) layers for these O(log N)-bit inputs. All moment values are computed mod p, power-sum divisions are invertible as degree+1<p. `floor.cpp` implements the same recurrence independently in GMP; binomial coefficient storage uses unsigned long and accelerator limited to degree <=32. The implementation's conservative field-operation bound for one raw update is O(k^5 log N) (O(k) regular phases times O(k^4) operations per layer, plus polynomial tail and setup), with extra integer bit costs. Recursion stack is O(log N) integer tuples, mixed-moment workspace O(k^2) field elements, plus polynomial coefficient arrays, subprocess and decoding workspace. No arrays of size N, L, or K are constructed. This is not an optimized bound, and the observed raw-update latency is a major limitation compared with the conditional Phase 13M sketch. Structured write measurement uses O(k) field operations plus weight/coordinate arithmetic.

## 5. Verification and resources

Two stages: `verify.py` tests weighted floor sums against brute force on small signed inputs, GMP against the Python reference on large-modulus cases, the exact dual identity and node/weight properties on every coordinate of five small cycles, and independently enumerated dense small fields via direct raw summation; actual update_raw and undo checks also use those small cycles. Full-width structured tests include deliberate unsafe addresses from the exact Phase 13M multiplier, adjacent addresses and last-block edges, canceled events and snapshot-only recovery; matched direct coefficient observer control. Full-width dual evaluations are tested separately. `raw_verify.py` observes only four raw point changes at an address selected on the old unsafe cut, reconstructs the four hidden coefficients, compares the snapshot to the independently generated structured weights and the inherited Phase 13K raw observer, and measures both raw update and recovery costs. The raw case is a specific stencil witness, not a benchmark for arbitrary dense-field input. All full-width guarantees follow from the algebra above, not the samples. See the actual receipt for counts and timings. Packed 1279-bit field residues are stored as 160-byte records: 320k bytes, i.e. 1280 bytes (1.25 KiB) for k=4; excludes configuration, arithmetic stack, C++ subprocess and decoding state, and communication overhead.

The classical ingredients (weighted Vandermonde / Reed-Solomon decoding, finite differences, Euclidean weighted floor sums) have known precedents; see FLINT's Reed-Solomon tutorial https://flintlib.org/doc/tutorials/algebra/reed-solomon.html and the weighted-floor-sum recursion in https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.26/LIPIcs.MFCS.2026.26.html. The particular orbit-block cancellation and dual-weight evaluator here are derived for the project and generalize to its stated gcd and block conditions. Priority has not been assessed. No hardware advantage, independent reproduction, arbitrary-field initialization, error robustness, or new gate compilation is claimed. Phase 13M may remain preferable for practical benign updates. Next: accelerate or compile the dual evaluator, quantify cleaned-ancilla cost, and compare against conventional direct coefficient sketches with matched access models.
