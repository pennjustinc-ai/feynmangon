# Phase 13E — Constructive two-scale information synthesis

Independent research extension, not included in GitHub v0.1.0. Python 3.10+, standard library only. Run `python verify.py` (without `-O`) to regenerate the exact verification receipt. `phase1.py` and `spectral.py` are inherited from Phase 13D. `synthesis.py` provides a random-access coefficient evaluator. This is conventional CPU arithmetic, not a new physical substrate or gate-level reversible compiler.

## Result

For the inherited modulus N, let f(i)=G_1236(i,0), g(i)=G_256(i,0). There exist two rational coefficient vectors u,v such that the cyclic convolution identity

    f*u + g*v = delta_0

holds exactly. This phase gives a closed construction and a polynomial-bit-complexity algorithm to extract any individual pair (u(i),v(i)) from a 1268-bit address, without constructing N-length vectors. For a sparse target sum_j w_j delta_{a_j}, its coefficients are sum_j w_j u(i-a_j) and sum_j w_j v(i-a_j). This is a succinct description of dense coefficients, not a sparse linear combination or an efficient general forward convolution evaluator. The impulse itself already has a simpler direct representation (an address and value); synthesis is useful specifically as a change of basis into the two-scale field dictionary.

## 1. Group-ring identities

Work over Q[T]/(T^N-1), identify T^i with the unit vector at index i, and use cyclic convolution for multiplication. For d|N define E_d=(d/N) sum_{j=0}^{N/d-1} T^(dj). It projects onto the d-periodic vectors, and E_d E_e=E_gcd(d,e). For a step l, put d=gcd(N,l), L=N/d and define the zero-mean inverse kernel

    H_l = sum_{j=0}^{L-1} (L-1-2j)/(2L) T^(jl).

Taking the cyclic first difference gives (1-T^l)H_l=1-E_d and E_d H_l=0, including L=1. The coefficient at i is zero unless d|i; otherwise use j=(i/d)*(l/d)^(-1) mod L. Inverses are modular inverses; negative steps are permitted.

Let q=2^1236, m=floor(N/(2q)), A=mq, B=1-(m+1)q. The Phase 13D certificate establishes a=gcd(N,A)=1280, b=gcd(N,q)=256, c=gcd(N,B)=5, 0<m<2^32, a=5b, c|a. The first-difference formula gives

    (1-T)(1-T^q) f = T^q (1-T^A)(1-T^B).

This identity follows by telescoping the two finite geometric sums; no division by 1-T is used at singular modes. Set

    u_high=T^(-q)(1-T)(1-T^q) H_A H_B.

Then f*u_high=(1-E_a)(1-E_c)=1-E_a. On the nonconstant b-periodic modes f has eigenvalue m (as in Phase 13D), and on the constant mode its eigenvalue S=sum_i f(i)>0. For h=N/2=mq+r, S=2[q*m*(m-1)/2+(r+1)*m]-m. Thus

    u = u_high + (E_b-E_1)/m + E_1/S,
    f*u = 1-E_a+E_b.

The missing component is W=E_a-E_b, the same 1024-dimensional subspace from Phase 13D.

## 2. Low-scale completion

Let vstep=2^256 and y=T^vstep. Restricted to W, y has order five in the sense that y^5 W=W and (1+y+y^2+y^3+y^4)W=0. With the Phase 13D residues for jump and wrap counts,

    (1-T)g W = -(1+y)y^(-1)(1-T^(vstep+1)) W.

On W, -(1+y) has inverse -(1-y+y^2-y^3+y^4)/2. This identity holds because multiplying (1+y) by the alternating polynomial gives 1+y^5. Since gcd(a,vstep+1)=1, the difference factor is invertible on W. On the a-periodic subspace, its centered inverse can be computed in the small ring Q[T]/(T^a-1); lift the a-periodic coefficients by multiplying by a/N. There is no missing constant-mode term because W has zero mean. Explicitly, if H'_l is the centered kernel on the a-cycle and W' = delta_0 - (1/5) sum_{j=0}^4 delta_{jb}, define

    v' = -(1/2) y(1-T)(1-y+y^2-y^3+y^4) H'_(vstep+1) W',
    v(i) = (a/N) v'(i mod a).

The identity (1-T)(g*v-W)=0 and zero mean imply g*v=W. Adding the top component proves f*u+g*v=delta_0. The code evaluates v by a constant-size sum of shifts of the small kernel. The independent folded first-difference verification checks every one of the 1280 residues at the full modulus. No Fourier approximation is used.

## 3. Random access to the dense top coefficients

The key nontrivial computation is the coefficient of H_A H_B at i. Set d=gcd(N,A), e=gcd(N,B), L=N/d, K=N/e. In this construction e|d. If e does not divide i, the coefficient is zero. Otherwise, for each j=0,...,L-1 the unique second orbit index is

    k_j = ((i-Aj)/e)*(B/e)^(-1) mod K = (r+s*j) mod K,

where r,s are reduced modulo K. The desired coefficient is

    sum_j (L-1-2j)(K-1-2k_j)/(4LK).

The constant part cancels because the first weights sum to zero, leaving [4 sum j*k_j - 2(L-1) sum k_j]/(4LK). Write k_j=r+s*j-K*y_j, y_j=floor((s*j+r)/K). Then only the first and weighted first moments of y_j are needed. Their Euclidean recursion also tracks the second moment.

For F=sum y_i, G=sum i*y_i, J=sum y_i^2, first normalize a=A0*m+a0 and b=B0*m+b0 in y_i=floor((a*i+b)/m); signed inputs are supported. Peel off A0*i+B0 using the ordinary power sums S1=n(n-1)/2 and S2=n(n-1)(2n-1)/6. After normalization, let h=floor((a0*(n-1)+b0)/m). If h=0 (or n=0), all reduced moments vanish. Otherwise transpose the staircase: t_j=ceil((m*j-b0)/a0), j=1..h. Compute its moments F_t,G_t,J_t with index j-1 and parameters (h,m,m-b0+a0-1,a0). Then

    F = n*h - F_t,
    G = h*S1 - (J_t-F_t)/2,
    J = n*h*h - 2*G_t - F_t.

Restore normalized terms with F+=A0*S1+B0*n, G+=A0*S2+B0*S1, and J+=2*A0*G_reduced+2*B0*F_reduced+A0^2*S2+2*A0*B0*S1+B0^2*n. Each nontrivial step strictly reduces the modulus as in Euclid's algorithm; the explicit stack avoids Python recursion limits.

The coefficient oracle uses four shifted H_A H_B coefficients and simple averaging terms. The number of arithmetic operations per coefficient is O(log N), with polynomially bounded bit sizes for this parameter family (the floor-moment intermediates and rational denominators are products of a fixed number of O(log N)-bit integers). This is polynomial bit complexity, not a constant-time computation as N grows. No N-length array or loop is necessary. For k sparse targets the algorithm makes O(k log N) arithmetic steps, plus the cost of exact rational coefficient arithmetic; arbitrary rational input weights may increase the bit lengths.

## 4. Representation complexity: an important limitation

For the particular synthesized top coefficient vector, H_A H_B is supported on multiples of 5. Since q mod 5=1, the four shifted high terms vanish for i=2 or 3 mod 5. At these i the averaging contribution in u is nonzero (S>m and b>1). Thus u has at least 2N/5 nonzero coefficients. For the low vector v, the full exact 1280-residue check finds every coefficient nonzero. Consequently this construction has N nonzero low-scale coefficients and at least 2N/5 nonzero top-scale coefficients. It is not a short list of translates. This does not prove that a different impulse synthesis cannot use fewer translates.

There is also a general obstruction to universal sparse synthesis: any finite dictionary spanning Q^N (including the 8N translates in the current design) has targets which require at least N nonzero dictionary coefficients. For k<N, the spans of all k-element subsets form a finite union of proper subspaces of Q^N, and such a union cannot cover a vector space over the infinite field Q (for example, take a product of nonzero linear forms each vanishing on one proper subspace). A basis of N dictionary elements gives a representation using at most N. This is a worst-case dimension bound, not a lower bound on this particular impulse. Similarly arbitrary b-bit-valued vectors contain bN bits of choices; no injective universally lossless description of bounded length shorter than bN bits can represent all of them. Structured coefficient programs avoid storing the list for special targets; they do not evade this bound.

## 5. Verification and scope

The receipt records 100117 heterogeneous verification units: signed floor-moment tests; small explicit inverse-kernel identities and weighted convolutions; complete small impulse and sparse-target convolutions over five analog cycles; 109 full-width local high-component difference checks; 100 full-width nonzero support checks; the complete 1280-residue folded low-component identity; and full-width shift/superposition checks. The symbolic identities prove the full result; numerical tests alone do not enumerate or certify a full N-dimensional convolution. Three batches of 12 sampled coefficient queries provide an illustrative CPU timing, about 3.12 ms per pair in the recorded run. No hardware experiment, full-length physical synthesis, arbitrary output target solver or independent replication is claimed.

The established mathematical tools include circulant group inverses, finite differences and Euclidean weighted floor moments. For related literature see *The group inverse of circulant matrices depending on four parameters* (2021), https://doi.org/10.1515/spma-2021-0149, and Appendix B of *Counting All Lattice Rectangles in the Square Grid in Near-Linear Time* (MFCS 2026), https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.26/LIPIcs.MFCS.2026.26.html. The specific two-scale right inverse and its coefficient evaluator are derived here for the inherited modulus; scientific priority is not established.
