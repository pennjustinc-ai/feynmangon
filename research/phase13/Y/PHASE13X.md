# Phase 13X — Continuous reversible restricted polynomial sums

## Scope and result

This is an extension of Phase 13W, not a complete generic Feynmangon observer. Given the original five integer parameters `(n,a,b,m,c)` and a public maximum power J and recurrence budget d, it generates the modular residues

    R[j] = sum_{0 <= i < n, (a*i+b) mod m < c} i^j mod p, 0 <= j <= J,
    p = 2^w - 1.

The integer parameters and both Euclidean histories, the weighted contractions, and the final combination are processed within one dual-rail Fredkin interpreter. No data-derived intermediate values are supplied by the host. Public coefficients and the gate schedule depend only on w, J and d. The output convention is XOR into clean output registers, with a separate reversible completion flag. If either history is incomplete, all output copies are suppressed. Inputs are preserved and the workspace is restored after forward computation. Applying the same clean XOR oracle a second time restores the full original machine state; the forward oracle includes the actual inverse execution of all internal compute steps. This is CPU gate simulation, not GPU or physical hardware execution.

## Exact identity and domain

Write x=a*i+b=q*m+r, 0<=r<m. For 0<=c<=m,

    1[r<c] = 1 + floor(x/m) - floor((x+m-c)/m).

Multiplying by i^j and summing establishes

    R[j] = P[j](n) + F[j,1](n,a,b,m) - F[j,1](n,a,b+m-c,m),
    P[j](n) = sum_{i=0}^{n-1} i^j.

This identity also applies at c=0 (all zero) and c=m (all ordinary power sums). The actual circuit first computes b0=b mod m by reversible variable-divisor division, then generates b1=b0+m-c using reversible addition and subtraction. The difference of floor sums is invariant under replacing b by b0. Since m<=floor(p/2), b1<2m<p and no offset overflow occurs. Input domain: 0<n<p, 0<=a,b<p, 0<m<=floor(p/2), 0<=c<=m; public 0<=J<=7, 1<=d<=1024, with power-sum denominators through J+2 invertible modulo p. Negative a or b is not directly accepted. Reduction to nonnegative residues is possible mathematically but not yet a compiled signed-input interface. Outputs are residues, not unrestricted integer sums. 0^0=1.

## Circuit architecture and accounting

The two histories share a single integer Floor workspace. Each uses the inherited Phase 13W sentinel and fixed-budget recurrence. The DAG computes the triangular family at total degree D=J+1, combines both weighted floor vectors and the ordinary power sums. A backwards liveness pass eliminates arithmetic operations not needed by the restricted outputs. It does not reclaim the previously allocated wires, so logical memory includes unused allocated DAG words. The final copy is controlled by the conjunction of the two terminal flags. Both polynomial computation and both histories are then reversed, and the offset arithmetic is reversed. The host handles only scheduling, public constants and verification. For the implementation:

    G_integer = 4*d*(490*w*w + 588*w + 71)
    G_transfer = 4*(d-1)*(26*w-2)
    G_offset = 112*w*w + 158*w
    G_total = G_integer + G_transfer + G_offset + G_contraction

The contraction count depends on the live public DAG and includes output control/copy and flag cleanup. It is measured by the interpreter. Logical storage and gate counts are constant across inputs sharing public w,J,d. Conservative inherited upper bounds are O(d*(J+1)^4*w^2) gate operations and O(d*(J+1)^4*w) logical bits. These counts exclude host templates, physical routing, decoder and public program memory. The main geometry modulus is not the same as the observation prime.

## Reproduction

Requires Python 3, C++17, GMP headers and libraries. Run `./build.sh`, `python3 verify.py small`, `python3 verify.py full1`, `python3 verify.py full0`, and `python3 verify.py fullboundary`. Do not use Python -O; assertions are essential. The small suite checks every listed case against explicit selected integer sums, plus insufficient and excess recurrence budgets. The full-width reference uses independent exact integer closed forms for selected prefixes, a descending-residue tail and all-selected boundaries. See receipt.json for completed results. No binary or generated adder template is required in the archive; build regenerates them. Source `restricted.cpp` is adapted from the actual Phase 13W interpreter. PHASE13W.md provides inherited recurrence proofs and context.

## Limitations and next frontier

The 2k measurement count from Phase 13N refers to persistent observation storage, not this circuit's much larger working memory. Generic dual-weight observation needs multiple restricted evaluations plus the orbit coordinates, prefix combinations and translations from Phase 13O. Phase 13O can cache the public first two terms P[j](n)+F[j,1](n,a,b,m); a one-recurrence circuit accepting that public baseline would cut duplicated recurrence work for fixed geometry. That specialization is not implemented here. Neither full-width degree-seven execution nor full-depth actual generic geometry calls are claimed unless explicitly recorded in the receipt. The supported full-width depths are illustrative, not a worst-case runtime guarantee. No hardware or energy advantage, independent replication, or mathematical priority claim is made. GitHub is unchanged.
