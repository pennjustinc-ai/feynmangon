# Feynmangon Phase 13A — exact distance-field correlation

Experimental extension to v0.1.0, not yet merged or published. Python 3.10+, standard library. Run `python verify.py` (without -O). `receipt.json` records the exact checks and three timed batches per method. The `phase1.py` dependency carries the established exact modulus.

## Theorem

For a cycle of n>=3 vertices, write n=2h+p with p in {0,1}, d(i,j)=min((i-j) mod n,(j-i) mod n), k=d(a,b). The dot product of the two unquantized distance fields is

    C(k) = h(h+1)(2h+1)/3 - (1-p)h² - hk² - p k(k-1)/2 + 2(k³-k)/3.

Proof: translation and reflection imply dependence only on k. The distance sequence f(i)=d(i,0) has cyclic second difference 2δ0−2δh for p=0, or 2δ0−δh−δ(h+1) for p=1. Since C is the cyclic autocorrelation of f, its second difference is 2f(k)−2f(k+h) for even n and 2f(k)−f(k+h)−f(k+h+1) for odd n. At k=0 it equals −2h; symmetry gives C(1)−C(0)=−h. For 1<=k<h it equals 4k−2h−p. The zero shift is the sum of squared distances, h(h+1)(2h+1)/3−(1−p)h². Summing the recurrence twice gives the stated cubic, including k=h. This is an elementary exact identity, not a claim of mathematical priority.

The algorithm requires a constant number of arbitrary-precision arithmetic operations. With w=ceil(log2 n), bit complexity is O(M(w)+w), where M is multiplication complexity (assuming standard linear-time addition, subtraction and fixed-divisor arithmetic; reduce canonical inputs by comparisons, not general division). Output is O(w) bits. The reference Python accepts noncanonical inputs and uses modulo. No constant bit-time claim. An independent baseline divides the arc into at most seven affine segments, computes their product sums using sums of powers, and has the same asymptotic complexity for two fields. Enumeration is a weaker O(n) arithmetic-operation baseline. The cubic is conventional integer arithmetic and not a substrate-specific advantage.

## Sparse corrections

For F(i)=d(i,a)+A(i), G(i)=d(i,b)+B(i), A and B zero outside finite dictionaries of unique canonical keys, expand the product:

    <F,G> = C(k) + sum_i A(i)d(i,b) + sum_i B(i)d(i,a) + sum_i A(i)B(i).

Only populated keys need be inspected. With hash dictionaries, expected O(|A|+|B|) key operations plus big-integer arithmetic. Values can be signed. This is not yet correlation of the original quantized 32-bit multiscale generator; unquantized distance fields are a separate extension. For a fixed output width z, XORing the result modulo 2^z into the output register while preserving inputs is an involution. This is a logical mapping, not a cleaned-ancilla Fredkin compilation or physical reversible computation. Use adequate width if the exact (rather than modular) result is required.

## Limits and next steps

No new GPU execution, no gate synthesis for correlation, no demonstrated advantage over a conventional implementation of the identical cubic. Benchmark compares one Python implementation to a general exact piecewise baseline and enumeration; does not bound best implementations. Relevant prior areas include cycle graph distance matrices and triangular wave autocorrelation. Priority not established. Next: exact correlation of the existing quantized multiscale fields, arbitrary arcs with sparse corrections, and a resource-accounted reversible compilation. Keep this experimental package separate from the public v0.1.0 tag.
