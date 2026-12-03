# Mathematical specification

The implemented cyclic address modulus is the least integer N ≥ 3 satisfying

    π − N sin(π/N) ≤ 1/(2·10^762).

Exact N:

    3214875667906916125641509632201046058228737366015061217983983920246877929326519894576899925573182793842871050828019790428585302081399091596950210288136868939054086328158462417873968828550257355242766283808100139079401257180153144961045400908125384474167700862815788747696603992256423593384464606037041453619875976950740622387267774436549226661157803552111719602088095165706375543040

N has 382 decimal digits and a 1268-bit address width. The criterion is an area error for a regular 2N-sided polygon inscribed in the unit circle (or equivalently an N-gon's half perimeter deficit). A literal N-sided polygon area would use (N/2) sin(2π/N) instead. The tolerance is an absolute area-error bound, not a proof of identical decimal rounding to 762 places. The computational object uses Z/NZ; no physical polygon or separate storage at each vertex is claimed.

The exact rational certificate in circuits/certify_area.py bounds π via Machin's formula and alternating arctangent series, then bounds x − sin(x) by x³/6 − x⁵/120 and x³/6. Strict separation at N and N−1, together with monotonicity, establishes minimality for the chosen criterion.

## Operations

- Translation T_k(i) = (i+k) mod N, inverse T_{−k}.
- Graph distance D(i,j) = min(|i−j|, N−|i−j|).
- Generated 32-bit word G_s(i,o) = floor(D(i,o)/2^s) mod 2^32.
- Sparse correction M(v): XOR of stored valid masks at v.
- Read F(v) = G_s(v,o) XOR M(v).
- Arc aggregation: sum G over the arc plus sum over occupied keys in the arc of F(v)−G(v).

The full prototype has 12 sparse slots of 32-bit payload each; it does not store independent data at all N addresses. Inputs are caller-validated; ancillas start clean. Fixed-scale base sums are selected externally.

## Whole-cycle identity

Sum of D(i,o) over the cycle is floor(N²/4). Closed-form structured aggregation is an algorithmic shortcut, also available to conventional computers.
