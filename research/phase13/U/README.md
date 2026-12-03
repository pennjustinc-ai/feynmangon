# Phase 13U — Reversible degree-two mixed-moment contraction

## Scope

This is a CPU simulation of a dual-rail Fredkin circuit. It extends Phase 13T's integer parameter generation with a backward polynomial contraction for degree <=2. The circuit input is the normalized recurrence history, not the final moment values. The full-width tests obtain that history from the Phase 13T gate interpreter via host-mediated invocations; the two stages are not a unified reversible machine. No high-degree dual observer, hardware, energy, or priority claim is made.

## Mathematical identity

For n,m positive and a,b nonnegative, define y_i=floor((a i+b)/m), i=0,...,n-1. Write a=A m+a0, b=B m+b0, and z_i=floor((a0 i+b0)/m). Let h=z_(n-1). If h>0 then a0>0. For t=0,...,h-1 the first index with z_i>=t+1 is

    x_t = ceil(((t+1)m-b0)/a0)
        = floor((mt+m-b0+a0-1)/a0).

This is exactly the child recurrence from Phase 13T. Define the child moments C0=sum x_t, C1=sum t*x_t, C2=sum x_t^2. At h=0 these are all zero. With P1=n(n-1)/2 and P2=n(n-1)(2n-1)/6, summing the threshold indicators gives

    sum z_i       = hn-C0
    sum i*z_i     = hP1-(C2-C0)/2
    sum z_i^2     = h^2 n-C0-2 C1.

The last identity uses z^2=sum_{t=0}^{z-1}(2t+1). Substituting y_i=A i+B+z_i gives the three parent moments.

The implementation carries six times each moment in Z/(2^w-1)Z. Set u=6n, s=3n(n-1), t=n(n-1)(2n-1); write c0,c1,c2 for six times the child moments. Then

    g0=h*u-c0
    g1=h*s-(c2-c0)/2
    g2=h*h*u-c0-2*c1
    Y=g0+A*s+B*u
    X=g1+A*t+B*s
    Z=g2+A*(A*t+2*g1)+B*(B*u+2*(g0+A*s)).

Division by 2 is a cyclic right shift modulo the odd Mersenne modulus, so it requires only a fixed wire-copy schedule. At w=1279 the prime modulus is coprime to six, and unscaled moments are uniquely obtainable by multiplication by 6^-1; the implementation returns the scaled representation, not an executed unscale operation. Small-width tests also include composite odd moduli, for which the scaled identities still hold (unscaling may not be possible).

## Circuit and resource accounting

Each of d layers generates 38 fresh words: 12 products, 25 additions/subtractions, one halving. Each product accumulates one controlled cyclic shift per multiplier bit, using the Phase 13Q compact adder. Intermediate values are retained through the backward traversal, then the three results are XOR-copied and the whole DAG is uncomputed. The public constant one is a retained input; the zero word is read-only. The template is fixed for declared width and depth, independent of the input bit patterns. The host validates canonical input histories and supplied depth. It does not validate all possible malformed histories against original a,b,m; the theorem assumes a correct complete history. No host-side moment calculation is used in gate execution.

Per addition/subtraction node: 74w-40 Fredkin operations (copy and compact modular adder). Per product node: w(79w-40). Halving: w. Every node is uncomputed once. The output copy costs 3w. Thus the full forward XOR oracle executes

    G(w,d) = d*(1896w^2 + 2742w - 2000) + 3w.
    M(w,d) = (42d+10)w - 2 logical bits.

The memory includes 4d history words, 38d intermediate words, 3 output words, two public constant words, and 5w-2 shared work bits. Binary rails = 2M+2. The complete inverse oracle repeats G gates. These are implementation counts, not optimality claims. The simulator stores mapped gate templates on the host; that memory is not included. Gate scheduling and GMP parsing/verification are host-side. Full-width histories must fit canonical words. Fixed maximum depth in this program is 1024 (not a proven universal sufficient budget).

## Reproduction

On a system with Python 3, g++ and GMP development libraries, run `./build.sh`, then `python3 verify.py`. `euclid_reference.cpp` and `compact.py` are inherited from prior phases. The script checks exact independently enumerated floor sequences at small widths and closed-form full-width sequences. Full-width integer history generation is checked against Python exact division, and all three scaled moment outputs against independent closed forms. Every contraction checks input preservation, clean scratch, dual rails, and complete inverse restoration. See `receipt.json` for completed results. `SHA256SUMS` covers the source, specification and receipt. Build outputs are not included in the archive.

## Remaining work

1. Generate and retain the complete integer recurrence within the same gate machine; handle padded termination and overflow, then uncompute it after moment output.
2. Generalize the backward contraction to the complete triangular high-degree table and optimize its large number of products and retained intermediates.
3. Integrate restricted power sums, signed offset normalization, and the Phase 13O dual-weight observer. Demonstrate recovery and reversal without host-computed history or weights.
