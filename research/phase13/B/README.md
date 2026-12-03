# Feynmangon Phase 13B — exact cross-scale field inner products

Experimental extension to v0.1.0, separate from the public repository. Python 3.10+, standard library only. Run `python verify.py` without `-O`. The included phase1.py and correlation.py are dependencies from prior phases. `receipt.json` includes the exact full 8×8 matrix as decimal strings and the measured batches. No upstream Aquarius assets are bundled.

## Definition

For n>=3, canonical origins a,b and start z, 0<=L<=n, nonnegative shifts s,t and positive widths p,q, let d(i,a)=min((i-a) mod n,(a-i) mod n). The field W_s(i,a)=(d(i,a)>>s) mod 2^p. Compute the integer sum of W_s(z+j,a) W_t(z+j,b) for 0<=j<L, using cyclic addresses. The original eight shifts are 0,32,256,512,768,1024,1200,1236 and both widths are 32.

## Proof of the periodic bit-pair method

1. Along a cyclic arc, each distance field is affine with slope +1 or -1 between its origin and its antipodal corner(s). Split at offsets of a, a+floor(n/2), a+floor(n/2)+1, and the corresponding three positions for b (mod n), retaining only interior cuts. There are at most seven half-open pieces. For odd n the plateau consists of two consecutive equal maxima; these cuts isolate its transition. Each piece of length m has values u+e*x and v+f*x, 0<=x<m, e,f in {-1,1}. For a singleton either slope is valid.
2. Expand both bit windows, giving p*q weighted bit pairs. For a negative slope use the exact identity u-x = ~(x-u-1); each bit is the complement of the corresponding bit of x-u-1. Inclusion-exclusion handles one or two complemented bits.
3. Let H_j=2^j and define P_j(y)=floor(y/(2H_j))*H_j+max(0,(y mod 2H_j)-H_j). The difference P_j(v)-P_j(u) counts bit-j ones in [u,v) for any signed integer endpoints; Python uses Euclidean division by positive divisors. For two increasing affine bits, reorder them so j<=k and put y=x+B, delta=A-B. The product bit_j(y+delta)*bit_k(y) has period 2H_k, because the lower period divides the higher. In each period the higher bit is one exactly on [H_k,2H_k). For y=Q*2H_k+r, 0<=r<2H_k, a signed antiderivative of this product is

    T(y)=Q*(P_j(2H_k+delta)-P_j(H_k+delta))
         + [P_j(r+delta)-P_j(H_k+delta) if r>H_k else 0].

   Therefore the overlap is T(B+m)-T(B). Multiply each bit-pair count by 2^(relative_j+relative_k) and sum, then sum the pieces. This proves the exact query for any canonical arc, odd or even n, and arbitrary positive word widths. For fixed 32-bit words, there are at most 7*1024=7168 bit-pair terms, regardless of n. Arithmetic is on large integers, not constant bit-time: for shifts and widths O(w) with w=bitlength(n), the method uses O(p*q) large-integer operations (plus a constant number of arc cuts); a conservative bit-complexity bound is O(p*q*M(w)) where M denotes integer multiplication complexity. Intermediate and output lengths are O(w+p+q) for the intended shifts.

## Independent carry/borrow DP

For each affine piece, transform decreasing affine values into complemented increasing values as above. Scan K=max(bitlength(m),s+p,t+q) binary positions from least to most significant. Branch on x's next bit, retain two carry flags for x+A and x+B, plus a borrow flag for x-m. This yields at most eight states per layer. Each state carries (count, sum of partial window A, sum of partial window B, sum of their products). If the next bits add weighted values da,db, the product moment updates as P'=P+da*sumB+db*sumA+count*da*db. The other moments update by adding count times the corresponding contribution. Merge identical states by componentwise addition. After K bits, retain only states with final borrow=1, precisely x<m. No higher input bits can contribute to the required words; all allowed x are included. This is an independent counting method (shared geometric partition and complement identity, distinct aggregation kernel). At most 8 states and 16 transitions per digit per piece, O(K) arithmetic operations, not O(1) bit cost. For fixed widths and shifts O(w), K=O(w); with shift/add implementation the conservative bit cost is O(w^2). Both algorithms run on ordinary computers.

## Sparse XOR corrections and reversibility

Let masks A,B be zero away from finite unique canonical keys (combine duplicate records by XOR first). Compute the base correlation, then for each key i in the union inside the arc add `(W_s(i,a)^A[i])*(W_t(i,b)^B[i])-W_s(i,a)*W_t(i,b)`. This is exact including overlapping edits, and uses only a finite union, expected O(|A|+|B|) dictionary operations plus big-integer arithmetic. The result is bounded by L*(2^p-1)*(2^q-1); bitlength(n)+p+q is a safe output width (1332 for the original fields). The map out -> out XOR result preserves inputs and is its own inverse. It has been tested as a logical mapping, not synthesized into cleaned-ancilla Fredkin gates.

The family is efficiently queryable under these inner products, not proved closed under arbitrary pointwise multiplication or general algebraic operations. No claim of independent writable storage at every vertex, new physics, quantum computation or thermodynamic reversibility.

## Verification and benchmark

19,327 recorded cases across 11,616 bit-pair cases; 600 signed affine cases; 6,720 small-cycle arc cases with varied scale pairs; 300 small sparse round trips; all 64 full-modulus scale pairs for fixed distinct origins; 24 randomized full-width arc, symmetry, split, correction and reversal trials; and three unquantized DP/cubic crosschecks. Each case can contain multiple assertions. The independent DP is cross-checked with enumeration on small inputs and with the periodic algorithm on astronomical inputs. All passed. Three alternating timed batches of four matched queries per method per modulus; see receipt.json for raw data. This is a limited CPU implementation comparison, not a best-known algorithm claim. Enumeration is included only where feasible; at the full modulus there is no enumeration measurement. No GPU experiment or reversible circuit resource certification was run in this phase. The literature search was preliminary and did not establish priority.

## Next steps

Implement an exact inner-product/Gram query interface for a finite dictionary of these fields and use it to compute squared distances or rational similarity measures without storing the full vectors. Investigate products of three or more fields via carry-state moment tracking (state and moment growth with number of factors must be accounted for), then compile a fixed resource-accounted reversible kernel. Compare any hardware implementation to the identical optimized conventional algorithms.
