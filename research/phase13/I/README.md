# Phase 13I — Sparse recovery from exact regional observations

Research extension of Feynmangon v0.1.0. Python 3.10+ standard library only. Run `python verify.py` (without `-O`) to regenerate the experimental receipt. `phase1.py`, `spectral.py`, `synthesis.py`, and `optimal.py` are inherited from Phase 13H; `quantized.py` and `correlation.py` are inherited from Phase 13B. New code is in `recovery.py` and `verify.py`. No GPU experiment, physical computation advantage, priority claim, or independent replication is asserted.

## 1. Setting and exact identity

Let N be the full 382-digit modulus in phase1.py. Write T for cyclic forward shift, D_j=1-T^j, q=2^1236, m=floor(N/(2q)), A=mq, B=1-(m+1)q. The top-scale field is f(i)=floor(D(i,0)/q), without word wrap because m<2^32. All products of fields and operators below are cyclic convolutions over Q. The Phase 13H telescoping identity is

    D_1 D_q f = T^q D_A D_B delta.

The integer certificate gives gcd(N,A)=1280 and gcd(N,B)=5; set L=N/1280. The hidden coefficient vector c has at most k nonzero rational entries. The original observed field is y=f*c. Our recovery theorem assumes 4k<L and exact, consistent observations of such a promised field. The threshold is sufficient, not shown necessary or optimal. Prior sparse uniqueness holds for k<L; the gap is unresolved.

## 2. Point-only impossibility

Let p=delta_a, c=T^(-q) D_1 D_q p and y=D_A D_B p. The inherited identity proves y=f*c. Both have exactly four distinct nonzero coordinates (for the full modulus, and the analogues used for this witness). Translating a gives N possible indexed witnesses. At each sampled coordinate x at most four choices of a make y(x) nonzero, since x-a belongs to the four-element stencil {0,A,B,A+B}. On the zero input, an adaptive deterministic point algorithm receives only zeros. If it stops after Q<ceil(N/4) queries, the union of excluded a values has cardinality <=4Q<N. Some nonzero witness is therefore indistinguishable from zero along that transcript. Hence guaranteed detection (and therefore recovery for the class of at most four nonzero coefficients) requires at least ceil(N/4) point queries in the worst case. This is a lower bound, not a tight upper bound, and is specific to point-only access and deterministic worst-case guarantees. It does not apply to stronger aggregate oracles. The four-point witness does not rely on the prior dipole support formula.

## 3. Regional energy and support location

Define h=D_1 D_q y=T^q D_A D_B c. Each D operator at most doubles support, so h has s<=4k nonzero coordinates. Access is by two callbacks: point(i)=y(i) and

    energy(l,r) = sum_{l<=i<r} h(i)^2

for half-open intervals inside [0,N]. Here energy is a mathematical squared norm, not physical energy. Query the whole interval once. If energy is zero, all its h values vanish. Otherwise bisect, query the left child, and infer right energy by subtraction. Repeat until all positive singleton intervals are found. Recover the signed rational h value at each singleton from four original point samples; verify its square equals singleton energy. There are at most s positive internal nodes per depth and depth <=ceil(log2 N)=1268. Thus at most 1+s*1268 <= 1+5072k energy observations and 4s<=16k original point observations suffice. Only nonempty interval branches are traversed; no full vector is constructed. This gives O(k log N) observation count, not a claim that an energy measurement is free or has constant bit complexity.

The energy oracle may be expressed using ten regional autocorrelation queries of the original field: let S={0,1,q,q+1} with weights (+1,-1,-1,+1). For C_I(a,b)=sum_{i in I} y(i-a)y(i-b), expand the square as E_I=sum_a w_a^2 C_I(a,a)+2 sum_{a<b} w_a w_b C_I(a,b). The Phase 13B correlation engine computes each pair for a known translated-field descriptor; arbitrary unknown-field oracle availability is an additional assumption. Merely having point access does not supply this operation efficiently.

## 4. Sparse integration lemma

For a step t, let g=gcd(N,t), J=N/g. Orbits have length J. In an orbit indexed by i=r+j*t mod N, solving D_t x=v is the recurrence x_j-x_(j-1)=v_j. Provided the orbit sum of v vanishes, all solutions differ by an additive orbit constant. If x has fewer than J/2 nonzeros in this orbit, its zero value is the unique strict majority. Sort the nonzero jumps of v by orbit index j=((i-r)/g)*(t/g)^(-1) mod J. The prefix sums between consecutive jumps (including wraparound) determine a piecewise constant solution up to an additive constant. Weight each constant by its interval length; shift the unique strict-majority value to zero. Expand only nonzero intervals, refusing to exceed the supplied support budget. Orbits with no jumps have zero sparse solution. This constructs the promised sparse solution exactly using sparse event sorting and rational arithmetic, not iteration over J. The implementation also checks the difference equation on sparse supports.

For recovery, undo T^q in h to obtain D_A D_B c. First apply the lemma for t=A to find u=D_B c with support <=2k: 2k<L/2 holds by 4k<L. Then apply it for t=B, whose orbit length is N/5=256L, to recover c with support <=k. Both stages are unique under the promise. This proves exact recovery of c, including arbitrary rational signs and cancellations, from the stated observations. No arbitrary off-model y certification is claimed: the filter can erase components outside the promised top-field model. The proof is independent of a specific observer implementation.

## 5. Tests and timing boundaries

The dense small-cycle observer constructs y independently by convolution, then filters its actual coordinates and builds an energy prefix sum. The full-width synthetic observer instead has a hidden sparse descriptor and uses the stencil identity to precompute the nonzero h values and a cumulative squared-energy table. The recovery routine receives only the point and energy callbacks and a budget, not the coefficient descriptor. Six separate energy checks use the inherited exact regional correlation algorithm (three intervals on a small cycle and three on the full N). These validate the energy identity but do not constitute a full correlation-backed recovery benchmark. Using correlation calls for all recovery measurements would be a separate performance study.

The receipt reports 500 generic sparse integration trials, 168 dense-observer recovery trials, 36 full-width recovery trials, 2,016 small-energy cross-checks, 77,280 explicitly checked small-cycle output coordinates, 450 full-width field samples, six independent correlation-energy checks, 330 point lower-bound witness checks and three rejection cases. Counts mix trials and coordinate checks and are not independent hardware experiments. Timing uses six trials per support budget, includes recovery and synthetic oracle calls, excludes observer setup, and does not measure acquiring regional energy from raw unknown data. Full-width theorem claims follow from the proof, not extrapolation. All experiments run on CPU; no new reversible circuit implementation is provided.

## 6. Open directions

- Improve the sufficient recovery threshold k<L/4 toward the uniqueness threshold k<L, or show sharper algorithmic obstructions.
- Replace adaptive energy queries with a smaller number of exact algebraic measurements (e.g. moments of h) and compare bit complexity and noise sensitivity.
- Establish what aggregate access can actually be supplied by a useful independent sensor or computational backend; point-only access has the lower bound above.
- Generalize recovery to multiple quantized scales and finite-precision/noisy observations. No robust recovery guarantee is made here.
- Phase 13G dense-residual absolute extraction and all-eight-scale optimal synthesis remain unresolved. Public v0.1.0 is unchanged.
