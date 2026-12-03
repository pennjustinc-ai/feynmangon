# Phase 13D — Spectral capacity of quantized cyclic fields

Independent research extension, not included in public v0.1.0. Python 3.10+, standard library only. `phase1.py` is the inherited modulus and circuit reference. Run `python verify.py` (without `-O`) to recreate `receipt.json`; `spectral.py` contains the exact symbolic certificate. No GPU, upstream Aquarius files, or N-length allocation is required.

## Definitions and exact result

Let n=2h be even, M=2^32, q=2^s, d(i)=min(i mod n,(-i) mod n), and f_s(i)=floor(d(i)/q) mod M. The translated field family consists of f_s(i-a) for every a in Z/nZ. Define F_s(z)=sum_{i=0}^{n-1} f_s(i) z^i. The circulant whose columns are these translates is diagonalized by the discrete Fourier basis; its rank over C is the number of nonzero F_s(z) at n-th roots of unity. For a family of circulants juxtaposed as columns, the rank counts modes at which at least one F_s(z) is nonzero. All matrices have rational entries, so the rank over Q equals the rank over C. We use this established circulant-matrix fact (see P. J. Davis, *Circulant Matrices*, 1979), not a new theorem about circulants in general.

For the exact implemented Feynmangon modulus N inherited in phase1.py, the coarsest existing scale s=1236 has rank N-1024. Its missing modes are exactly the 1280-th roots of unity which are not 256-th roots of unity. The existing scale s=256 is nonzero on all of those modes. Thus the two translated families together have rank N, and the entire eight-scale family also has rank N over Q. This is a span result, not a finite basis of two vectors, an efficient universal representation, a claim that scale 256 alone is full rank, or independent memory at each logical vertex.

## Proof: first difference and unwrapped rank formula

For n-th roots z, let S(m,q;z)=sum_{j=1}^m z^(jq), with the empty sum zero. Put m=floor(h/q), t=floor(m/M). The cyclic first difference f(i)-f(i-1) has a jump of +1 at jq and -1 at n-jq+1 for j=1,...,m; at wrap jumps subtract M times the corresponding pair with j a multiple of M. (All indices are modulo n; this holds also when jq=h.) Hence

    (1-z)F_s(z) = S(m,q;z) - M S(t,Mq;z)
                 - z [S(m,-q;z) - M S(t,-Mq;z)].

For m>0 and m<M the wrap term is absent. If z != 1 and z^q=1, the expression is m(1-z), so F_s(z)=m != 0. If z^q != 1, use S(m,-q;z)=z^(-(m+1)q) S(m,q;z). The missing modes are exactly

    {z : z^n=z^(mq)=1, z^q != 1} union
    {z != 1 : z^n=z^((m+1)q-1)=1}.

The constant mode is positive since the field is nonnegative and nonzero. Define a=gcd(n,mq), b=gcd(n,q), c=gcd(n,(m+1)q-1). Since b divides a and gcd(b,c)=1, the zero count by inclusion-exclusion is a-b+c-gcd(a,c). This is a general formula for even cycles and unwrapped, nonzero quantized fields, with the stated integer q. It is not claimed as an unprecedented mathematical identity.

For N and q=2^1236, exact integer calculations yield m=1358499695 < 2^32 and (a,b,c)=(1280,256,5). The roots of order dividing 5 other than 1 are already included in the first set. Therefore the missing-mode polynomial is

    (z^1280-1)/(z^256-1) = 1+z^256+z^512+z^768+z^1024.

There are exactly 1024 zeros. The gcd of F_1236(z) and z^N-1, as monic polynomials over Q, is this polynomial, since z^N-1 has simple roots. No explicit huge polynomial was constructed.

## Proof: second-scale completion

Set q=2^256, m=floor((N/2)/q), t=floor(m/M). Exact residues are m mod 5=3, t mod 5=0, q mod 5=1, gcd(1280,q+1)=1. On each missing root of the top field, z^1280=1 and z^256!=1. Then y=z^q has exact order 5, because q is a power of two divisible by 256. Also M mod 5=1. The wrap sums S(t,±Mq;z) vanish by complete periods of length 5. The remaining sums are A=y+y²+y³=-(1+y^-1) and B=y^-1+y^-2+y^-3=-(1+y). They are both nonzero, and A=y^-1 B. Thus (1-z)F_256(z)=B(y^-1-z). This can vanish only if z^(q+1)=1. The gcd condition excludes every nontrivial 1280-th root satisfying this, completing the proof.

The independent arithmetic check folds the first difference into arrays of length d for d=5*2^j, j=0,...,8, by full periods plus a tail, then calculates its remainder modulo the corresponding monic cyclotomic polynomial. All nine top remainders are zero and all nine scale-256 remainders are nonzero. Since the cyclotomic polynomials are irreducible over Q, these tests verify all 1024 candidate missing modes exactly. The root orders' degrees sum to 1024. They are not floating-point Fourier tests.

## Sparse completion of the top family

Let U be the rational span of all top-scale translates. Its orthogonal complement W consists of length-N vectors periodic with period 1280, whose entries within each of the 256 residue classes modulo 256 sum to zero over one period. This is equivalent to Fourier support on the missing roots above: the period condition restricts support to 1280-th roots; averaging over shifts by 256 projects onto 256-th roots, which must vanish. The decomposition is rational.

Let T=N/1280. The orthogonal projector P onto W has entries

    P[a,b] = (1/T) * (1_{a=b mod 1280} - (1/5)*1_{a=b mod 256}).

This follows by first averaging over the T copies of each 1280 residue, then subtracting the mean over its five-element group. For a collection A of single-address, nonzero changes to top fields (with the original top family included), subtract the corresponding original field to obtain scaled unit vectors e_a. XOR by a nonzero mask changes the integer field value by a nonzero signed integer; scaling does not alter rational rank. Let r_c count distinct residues modulo 1280 among addresses in A that equal c modulo 256. Within group c, the projected unit vectors are proportional to the five centered coordinate vectors; their only relation is the sum of all five, and any four are independent. Different groups have disjoint support. Consequently

    dim(U + span{e_a : a in A}) = N-1024 + sum_{c=0}^{255} min(4,r_c).

The formula applies to separate single-address edits (or independent unit-vector directions), not to arbitrary bundled multi-address corrections treated as one vector. In particular 1024 suitably chosen separate edit directions suffice and are necessary to complete U by edits alone. Addresses 0 through 1023 suffice. Three addresses congruent modulo 1280 add just one dimension to U, even if they are distinct logical addresses. The existing 12-slot bank does not hold 1024 independently writable edits simultaneously. The result is a property of the mathematical span, not a change to the storage architecture.

## Verification and scope

The verification suite uses exact rational polynomial gcd on 134 small unwrapped fields, direct first-difference folds on 3332 small quantized fields/order combinations, 360 small projected Gram-rank checks, 240 projector idempotence entry checks, and 100 full-width sparse Gram-rank trials. Additionally it checks nine cyclotomic orders and three explicit sparse examples. Total 4178 heterogeneous verification units, not statistical independent trials. The general proof above, rather than small-case enumeration, establishes the full-width result. `receipt.json` contains the full modulus, exact ranks, residues, cyclotomic remainders and counts. Timing is illustrative only. No new gate compilation, hardware experiment, independent replication or claim of mathematical priority. The Fourier framework has established precedents; the explicit certificate is specific to the project's modulus and scale choices. A later phase should derive efficient synthesis of selected target vectors and bounds on coefficient size and number of translated fields; full span alone does not imply succinct arbitrary-vector synthesis.
