# Phase 13H — Exact synthesis minima and random-access absolute coefficients

Independent research extension of Feynmangon v0.1.0, continuing Phase 13G. Standard-library Python 3.10+. Run `python verify.py` without `-O`. Inherited `phase1.py`, `spectral.py`, `synthesis.py`, `compression.py`, `residual.py` are unchanged from Phase 13G. New `optimal.py` implements the results below. No hardware benchmark, novel physical computation mechanism, mathematical priority, or independent replication is claimed.

## 1. Setting and inherited identities

Let N be the exact even modulus in `phase1.py`, q=2^1236, M=2^32, m=floor(N/(2q))=1,358,499,695<M. Let T shift an N-periodic vector forward one coordinate, δ be the impulse at zero, and f(i)=floor(D(i,0)/q) (no word wrap because m<M). Write D_k=1-T^k, A=mq, B=1-(m+1)q. All products are cyclic convolutions over the rationals. The inherited first-difference jump train gives

    D_1 D_q f = T^q D_A D_B.

Indeed D_1 f = sum_{j=1}^m (T^(jq)-T^(1-jq)), and D_q telescopes both progressions. Direct integer checks give b=gcd(N,q)=256, d=gcd(N,A)=5b=1280, gcd(N,B)=5, q=1 mod 5, and N/b odd. Let L=N/d. E_k is averaging onto k-periodic vectors for k dividing N. The inherited spectral proof identifies ker(f*)=W=range(E_d-E_b): exactly the d-periodic vectors whose five values in each residue group mod b sum to zero. The rank is N-1024. For clarity, '*' denotes convolution, not multiplication of coordinate values. Every two solutions of f*c=y differ by a vector in W.

## 2. Exact nullspace support and uniqueness theorem

A nonzero member w of W is constant on each residue class mod d. Each such class contains L vertices, and the group zero-sum condition implies at least two distinct nonzero residue classes. Equality is attained by opposite nonzero values on two classes in the same group. Thus

    min_{0!=w in W} ||w||_0 = 2L = N/640.

If c has K<L nonzero coefficients, every distinct solution c+w has support at least 2L-K>K, by the triangle inequality for support cardinality. Hence c is the unique minimum-support top-only representation of f*c. This is a uniqueness certificate for an already specified sparse representation, not an efficient algorithm for finding arbitrary unknown sparse coefficients. It concerns rational coefficients, not the prototype's 12 physical storage slots or arbitrary storage capacity. The threshold L-1 is approximately 2.512e378; it is a logical dictionary support bound.

## 3. Absolute coefficient oracle for sparse admissible targets

Given y=sum_{a in S} v_a δ_a with finite explicit support S, let t_r=sum_{a=r mod d} v_a. Then y is in the top span iff t_(c+jb) is independent of j=0,...,4 for every c mod b. This is exactly E_d y=E_b y, using the kernel characterization and symmetry of the convolution operator. The implementation checks this via a sparse dictionary of folded residues.

The inherited inverse on the top span is

    u=T^(-q) D_1 D_q H_A H_B + (E_b-E_1)/m + E_1/S_f,

where H_k is the zero-mean orbit inverse D_k H_k=1-E_gcd(N,k) and S_f=sum_i f(i). (The averaging operators are identified with their convolution kernels.) The inherited Phase 13E implementation computes H_A H_B(i) by one Euclidean weighted floor-sum evaluation. Consequently c(i)=sum_a v_a u(i-a) is an exact absolute coefficient, with O(|S| log N) arithmetic steps, excluding bit-operation costs and the input weights' bit lengths. All coefficients are rational. This resolves absolute extraction for sparse targets in the top span; it does not integrate the Phase 13G orbit difference for the dense residual δ+G_512 or δ-G_1200/M. A single impulse is not admissible for the top scale alone.

## 4. Exact minimum support of a two-point target

For target y=D_A δ=δ_0-δ_A, define the ungauged coefficient vector

    c=T^(-q) D_1 D_q H_B.

It is a solution because f*c=D_A D_B H_B=D_A(1-E_5)=D_A (A is a multiple of 5). It need not be the zero-nullspace-gauge solution; that one is c-E_d c, since E_b c=0. With h(x)=H_B(x),

    c(i)=h(i+q)-h(i+q-1)-h(i)+h(i-1).

Set K=N/5=bL. The kernel h is zero outside multiples of 5. For x divisible by 5, h(x)=(K-1-2j)/(2K), j=(x/5)*(B/5)^(-1) mod K. Because q=1 mod 5, c(i) is h(i+q) at residue 4 mod 5, h(i-1) at residue 1, -(h(i)+h(i+q-1)) at residue 0, and zero elsewhere.

**Lower bound.** On each residue class mod d in the two single-h cases the coefficient values are pairwise distinct, since j is a bijection on the corresponding orbit class. In the sum case let t=((q-1)/5)*(B/5)^(-1) mod K. Equal values require equal j+(j+t mod K); two distinct such j must differ by K/2. But j is fixed mod b within each residue class mod d, and K/2 is not divisible by b because L is odd and b is even. Thus distinctness holds on all 3b active residue classes. Adding any nullspace vector adds a constant to each class; it can set at most one of its L distinct values to zero. Therefore every solution has at least 3b(L-1) nonzero coefficients.

**Attainment.** For each c0 mod b, choose i0=0 mod 5, i0=c0 mod b (CRT). The anchors i0-q, i0, i0+q are in the three active residue classes of the same group. Their coefficients sum to zero: h(i0), -(h(i0)+h(i0+q-1)), h(i0+q-1). Subtract these three anchor values from their entire respective classes and leave the other two classes unchanged. The resulting gauge is in W. It makes exactly one coefficient zero in each active class, and none of the inactive classes nonzero. Thus the exact minimum is

    K_min(δ_0-δ_A) = 3b(L-1) = 3N/5 - 768.

The same holds under translation and nonzero rational scaling. `optimal_dipole` implements the attaining solution with a constant number of modular inversions and rational operations per query, with polynomial bit complexity in log N. No N-length array is allocated for a query. This is approximately 1.929e381 top translates despite a two-address target. It is not a minimum for the whole eight-scale dictionary.

## 5. Exact sparse synthesis of a four-point stencil and its superpositions

For any finitely supported seed p, take y=D_A D_B p and c=T^(-q) D_1 D_q p. The inherited identity proves f*c=y. Both y and c have at most 4||p||_0 nonzeros and can be generated directly from the seeds without enumeration. If ||c||_0<L, Section 2 guarantees that c is uniquely optimal among top-only representations. In particular, for p=δ_a the target has four distinct signed impulses at a,a+A,a+B,a+A+B, and c consists of four distinct top translates at a-q,a+1-q,a,a+1 with signs +,-,-,+. Both sets of coordinates are distinct for the full modulus (q>1, A nonzero even, B odd, A+B=1-q not zero modulo N). Thus exactly four top translates are required. Contrast with the two-point target of Section 4. The comparison concerns explicit dictionary coefficients, not the description length of targets, which are both succinct.

## 6. Verification and performance

`verify.py` rechecks the inherited full-width spectral certificate, explicitly reconstructs the two-point target with both ungauged and minimum-support coefficients for eight smaller cycles (170 through 660 vertices, q=16), verifies the absolute inverse on all their coordinates and on balanced five-point targets, checks residue injectivity, gauges, nullspace examples and stencil reconstructions. Full-width checks cover all 256 gauge groups, 120 random absolute-oracle/gauge/translation trials, and sampled stencil evaluations including discontinuities and target coordinates for 25 three-seed cases. Full-dimensional statements follow from the proofs, not sampled tests. `receipt.json` reports exact counts and three batches of 40 CPU coefficient queries for each method; times include arbitrary-precision rational computation and are illustrative, not isolated kernel performance. There is no claim of constant bit complexity or full-vector extraction in constant time. The word "optimal" is restricted to top-only explicit support.

## 7. Open gates

- Absolute coefficient extraction for the Phase 13G dense one-secondary-field residual remains open. Higher-dimensional weighted lattice sums or a different factorization may help.
- Lower bounds and optimal representations across the full eight-scale dictionary remain open. The dipole theorem cannot be used as such a bound.
- Explore practical applications of the sparse-uniqueness theorem (e.g. recovery algorithms with access to structured observations), and characterize broader sparse stencil target families.
- No new reversible gate compilation, hardware speed or energy advantage, or priority claim. The original v0.1.0 repository is unchanged by this extension.
