# Phase 13G — Synthesis support lower bounds and random-access orbit differences

Independent research extension of Feynmangon v0.1.0. Standard-library Python 3.10+. Run `python verify.py` without `-O` to regenerate the receipt. Inherited `phase1.py`, `spectral.py`, `synthesis.py`, `compression.py` come from Phase 13F. New files: `residual.py`, `verify.py`. This is exact conventional CPU arithmetic, not a new GPU or physical computing experiment.

## 1. Scope and result

Use the exact even modulus N, M=2^32, top scale q=2^1236, top generator f(i)=floor(D(i,0)/q) mod M, and cyclic convolution over Q[T]/(T^N-1), where T shifts a vector one step. Let g be the generator at w=2^s. From Phase 13F, on the missing-mode space W, g acts as -1 at s=512 and M at s=1200. Thus, for alpha=-1 or 1/M respectively, r=delta_0-alpha*g belongs to the span of top translates. The equation f*c=r has a solution. The full impulse is f*c+alpha*g. Translation gives the same results for any common origin.

We establish a lower bound on the support of every such c (including noncanonical solutions) and a random-access oracle for the difference c(i)-c(i-A), with A=floor(N/(2q))*q. We do not supply a full coefficient oracle for this revised construction or prove its globally minimal support across all eight scales.

## 2. Support lower bound

Write m=floor(N/(2q)), l=floor(N/(2w)). The cyclic first difference of g is the signed jump train

    (1-T)g = sum_{j=1}^l (T^(jw)-T^(1-jw))
             - M sum_{j=1}^floor(l/M) (T^(jMw)-T^(1-jMw)).

The first train has 2l distinct positions: forward jumps lie in [w,N/2], reflected jumps in [N/2+1,N-w+1]. The wrap correction changes each affected jump from magnitude 1 to magnitude M-1, never zero. Neither train contains 0 or 1 (w>1). Consequently (1-T)r has exactly 2l+2 nonzero entries for both choices of nonzero alpha. The top field has exactly 2m nonzero first differences; here m=1,358,499,695<M, so there are no wrap corrections.

If c has K nonzero entries, (1-T)(f*c) is a linear combination of K translates of (1-T)f. Its support lies in their union, whose cardinality is at most 2mK, regardless of rational coefficients or cancellation. Thus

    K >= ceil((l+1)/m).

For s=512 this is approximately 8.82504e217; for s=1200 it is exactly 68,719,476,750. The complete representation additionally contains one secondary translate. The Phase 13F basis gives the upper bound K<=N-1024 for either choice. These are bounds on numbers of explicit dictionary translates, not arithmetic operations or description length. They do not compare actual optimum total supports of the two choices. Different secondary-field counts, locations, or scales may admit better constructions. In particular these bounds do not apply to arbitrary representations of the impulse in the full dictionary.

## 3. Exact difference oracle

Let A=mq, B=1-(m+1)q. Phase 13E established

    (1-T)(1-T^q)f = T^q(1-T^A)(1-T^B).

Let E_d denote averaging onto d-periodic vectors for d|N. H_B is the zero-mean orbit inverse with (1-T^B)H_B=1-E_gcd(N,B). The gcds are gcd(N,A)=a=1280, gcd(N,q)=b=256, gcd(N,B)=5. Phase 13E gives the top pseudoinverse

    u=T^(-q)(1-T)(1-T^q)H_A H_B + (E_b-E_1)/m + E_1/S,

where S=sum_i f(i). A solution is c=u*r. Every other solution differs by an element of W=range(E_a-E_b). All those differences are annihilated by 1-T^A, as are the averaging terms of u. Because r is in the top span, E_a r=E_b r, so (1-T^q)E_a r=0. Applying the orbit difference to u*r therefore yields

    (1-T^A)c=T^(-q)(1-T^q) H_B (1-T)r.

This is independent of the choice of nullspace correction. It is also a solution of the local stencil

    (1-T^B)(1-T^A)c=T^(-q)(1-T^q)(1-T)r,

since E_gcd(N,B)(1-T^q)(1-T)r=0: gcd(N,B)=5 divides a, and the only surviving a-periodic part of r is b-periodic, which is killed by 1-T^q.

To compute the result, only H_B convolved with the two signed jump trains and the two impulse differences is needed. For a generic progression sum sum_{j=1}^L H_B(x-jw), let d=gcd(N,B), K=N/d, p=d/gcd(d,w). The nonzero terms require wj=x mod d. If the congruence has no solution, the sum vanishes. Otherwise the eligible indices form a progression j=j0+p*t with 0<=t<C. If K=1 the inverse kernel is identically zero; otherwise each term is (K-1-2k_t)/(2K), with k_t=(r0+s*t) mod K computed using the inverse of B/d modulo K. Thus its sum is

    [C(K-1)-2(C*r0+s*C(C-1)/2-K*sum_t floor((r0+s*t)/K))]/(2K).

The final floor sum uses the Euclidean recursion already implemented and verified in Phase 13E. This computes an orbit difference with O(log N) arithmetic steps in a fixed number of calls, excluding bit-operation costs; integer and rational operands have polynomial bit size. No N-length allocation occurs. Finite sparse sums of same-origin residuals generalize by linearity. The oracle does not return c(i) itself: integration along an orbit and gauge normalization remain outstanding. A bounded window of relative coefficients can be extracted by telescoping, at one oracle evaluation per step. Large arbitrary windows are not shown to be efficient.

## 4. Verification

`verify.py` checks 15,518 heterogeneous verification units: 4,000 random signed progression sums against explicit enumeration; every coordinate of the inherited 2,690-vertex analogue for four separate checks (coefficient difference against direct convolution of the pseudoinverse, local stencil, residual first differences, complete residual reconstruction); 367 full-width local stencil checks per scale (including points at and adjacent to jump locations); 12 full-width translation checks per scale. The inherited spectral certificate and full folded scalar-kernel equalities are also checked but not counted in that total. The small analogue explicitly constructs its vectors, but no full-width vector or convolution is enumerated. The full-width result rests on the algebraic identities, not on sampling alone.

Three batches of 12 random-access orbit difference queries per scale provide illustrative CPU timing. They do not measure full synthesis or coefficient extraction. The lower bounds and the difference identity hold for the inherited exact modulus. The code assumes valid input parameters and the documented spectral preconditions; the generic progression function is tested separately. There is no claim of mathematical priority, independent replication, reversible gate synthesis or hardware advantage.

## 5. Next task

Integrate the orbit difference using a higher-dimensional floor-sum or lattice-counting algorithm (or a different representation), and bound its bit complexity. Separately investigate representations using multiple secondary translates or the entire eight-scale dictionary. A short algorithm describing dense coefficients is not a short explicit linear combination; an impulse is already succinct as an address and value. The practical objective is a useful structured transform or extraction algorithm rather than a purported universal compression scheme.
