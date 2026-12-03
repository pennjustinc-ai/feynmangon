# Phase 13F — Exact spectral-quotient support minimization

Independent experimental extension of Feynmangon v0.1.0; not yet published on GitHub. Python 3.10+, standard library only. Run `python verify.py` (without `-O`) to reproduce the verification receipt. Inherited files: phase1.py, spectral.py, synthesis.py. New: compression.py and verify.py. No GPU required.

## Setup

The cycle has the exact modulus N in phase1.py. Let f_s(i)=floor(min(i mod N,(-i) mod N)/2^s) mod M, M=2^32. Translates T^a f_s have center a. Use rational coefficients. Phase 13D proves that the coarsest scale 1236 has circulant rank N-1024 and missing roots W = {z:z^1280=1,z^256!=1}. We recheck its arithmetic certificate. Write U=span of top translates, W also for the missing-mode subspace, and P for its orthogonal projection. U=W^perp. This uses standard diagonalization of circulants at roots of unity.

## 1. Scalar completion theorem

For q=2^s, m=floor(N/(2q)), t=floor(m/M), the cyclic first difference is

    (1-z)F_s(z)=S(m,z^q)-M S(t,z^(Mq)) - z[S(m,z^(-q))-M S(t,z^(-Mq))],
    S(k,y)=sum_{j=1}^k y^j.

For each z in W, and s=512 or 1200, q is divisible by 256 and q mod 5=1, so y=z^q has exact order 5; M mod 5=1. For s=512, m mod 5=4 and t mod 5=0. Hence both unwrapped sums equal -1, wrap sums vanish, and F_512(z)=-1. For s=1200, m mod 5=0 and t mod 5=4; the unwrapped sums vanish and wrap sums equal -1, yielding F_1200(z)=M. Division by 1-z is valid since 1 is not in W. These residues are checked by the exact difference folding and 18 independent cyclotomic remainder checks, for both scales on all nine possible root orders.

Therefore P T^a f_512=-P e_a and P T^a f_1200=M P e_a, where e_a is the impulse. Since P e_a != 0, no top-only representation can synthesize it. One non-top translate (coefficient -1 at scale 512, or 1/M at scale 1200) is sufficient for the missing component. This is an exact optimum for the number of non-top translates, NOT for total support or synthesis time. The residual e_a+T^a f_512 belongs to U and generally requires many top coefficients. No full-width random-access oracle for these revised top coefficients is supplied.

## 2. Exact support minimization in the quotient

Set B=256, d=5B=1280. Folding an N-vector x gives t_r=sum_{i congruent r mod d} x_i. It intertwines cyclic convolutions. Centering on the quotient is C(t)_r=t_r-(1/5)sum_{j=0}^4 t_{r mod B+jB}. It removes exactly the modes in the quotient that are not in W. Equality of centered folds is equivalent to equality after P on the N-cycle. The N-dimensional projection itself repeats the centered fold divided by N/d.

For top+scale512 synthesis of an arbitrary target x with known folded totals t, let c be folded coefficients of scale512. Then the necessary and sufficient condition for the residual to lie in U is C(c)=-C(t). Thus c=-t+v where v is constant within each five-residue group. One nonzero coefficient at any representative of a residue implements that folded coefficient; each nonzero folded coefficient requires at least one original translate. In a group the optimal choice is to subtract its most frequent value (equivalently add the most frequent t value). The exact minimum number of scale512 translates, when the rest of the representation uses only top fields, is

    L(t)=sum_{c=0}^{255} [5-max_v count{j:t_(c+256j)=v}].

Always 0<=L<=1024, and for K explicitly listed nonzero target edits L<=K. Computing the folds takes O(K) modular reductions/additions, and group optimization takes O(B) bounded-size group operations, with bit costs for arithmetic not suppressed in a hardware interpretation. The input can be sparse rational edits, not an arbitrary dense vector magically available at no cost.

For scale256 instead, Phase 13E supplies the unique centered inverse coefficients on W. Folding its periodic low coefficient function multiplies by N/1280. Exact rational convolution on the 1280-residue quotient verifies the centered solution against the projected impulse. Each five-residue group has multiplicity pattern (1,2,2), verified at all 256 groups. The scale256 operator is nonzero at every missing mode (13D), so any other folded solution differs by a group constant. Hence its optimal non-top support is exactly 256*(5-2)=768, attained by canceling either duplicated value in each group. Translation preserves this optimum for any impulse origin. This improves on the dense low coefficients of 13E. It is not an assertion that the 13E full coefficient oracle has been superseded for extraction.

## 3. Explicit fixed basis and total support upper bounds

Let E={0,...,1023}. The top translates indexed by addresses outside E are independent: a coefficient vector in the nullspace of the top circulant lies in W, is 1280-periodic, and sums to zero within each five-residue group. If it vanishes at all indices of E, then four of five entries of every group are zero, so all five are zero. There are N-1024 such top columns, hence they form a basis of U.

The 1024 scale512 translates centered in E have independent missing-mode projections by the same centered-coordinate argument (four of five centered unit vectors are independent). Their union with the above top columns is an explicit basis of the complete rational vector space, of size N. It requires only a rule to specify the index set, not enumeration of N columns. For any sparse target, the fixed-basis scale512 coefficients at r in E are t_(r mod 256+1024)-t_r; all other scale512 coefficients zero. The top coefficients exist uniquely in the fixed basis; computing them efficiently at full width is a separate problem.

Allowing a freely selected scale512 translate for a single impulse gives total support at most (N-1024)+1=N-1023. Using scale256 gives at most N-1024+768=N-256. These are upper bounds, not exact optima; both are still astronomical. The new result is the precise quotient completion optimum, not a practical universal sparse representation or physically realized memory.

## 4. Checks and limitations

The receipt counts 10,874 heterogeneous verification units: 3840 projected kernel coordinates, 18 cyclotomic remainders, 256 group minima, 2560 scale256 convolution coordinates, 200 full-width sparse target trials, 1280 fixed-basis impulse residues, 30 independent direct-fold coordinates on an analogue, and 2690 explicit full-basis reconstruction coordinates on that analogue. The analogue uses n=2690, M=16, top q=128, previous completion q=8, scalar completion q=16, B=2. Direct full-cycle convolution after clearing rational denominators reconstructs the impulse using the inherited top inverse and normalized top-basis coefficients. Proof, not extrapolation from the analogue, establishes the full-width conclusions.

Benchmark measures only 12-edit scale512 quotient optimization, not complete synthesis: three batches of 50 queries. No full N-length allocation, new GPU experiment, independently replicated result, priority claim, or new reversible gate compilation. The minimum total number of translates across all eight scales and efficient random-access evaluation of the revised top coefficients remain unresolved. The next task is to develop a compact evaluator for the top residual and test whether any useful patterns admit genuinely small total support.
