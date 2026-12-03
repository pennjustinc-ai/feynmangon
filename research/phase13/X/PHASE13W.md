# Phase 13W — Generalized reversible mixed moments

## Scope

The Phase 13V continuous Fredkin interpreter is extended from three six-scaled degree-two moments to every **unscaled modular moment** F[r,s] = sum_{i=0}^{n-1} i^r floor((a*i+b)/m)^s mod p, for r+s <= D. The public degree is supported from 1 to 8, subject to invertibility of 1,...,D+1 modulo p=2^w-1. The circuit receives only n,a,b,m and the public width, degree and recurrence budget. Its integer history, all intermediate moments, and its polynomial workspace are generated and uncomputed inside the same gate interpreter. Public polynomial coefficients are initialized as retained constants; no data-derived intermediates are supplied by the host. Outputs are modular residues, not unrestricted integers. 0^0=1. Output order is total degree t ascending, then r ascending with s=t-r.

## Recurrence proof

Let P_r(x)=sum_{i=0}^{x-1}i^r. It is a polynomial of degree r+1, with P_0=x. Compute public polynomial coefficients by telescoping:

    P_r(x) = (x^(r+1) - sum_{j=0}^{r-1} binom(r+1,j) P_j(x))/(r+1).

Write a=A*m+a0, b=B*m+b0 and z_i=floor((a0*i+b0)/m). For n>0 let h=z_(n-1). If h>0, necessarily a0>0. For 0<=t<h, the first index with z_i>=t+1 is

    c_t=ceil((m*(t+1)-b0)/a0)=floor((m*t+m-b0+a0-1)/a0).

Then use the telescoping expansion z_i^s=sum_{t=0}^{z_i-1}((t+1)^s-t^s). Exchanging finite sums gives, for s>0,

    Z[r,s] = P_r(n)*h^s - sum_{t=0}^{h-1} ((t+1)^s-t^s)*P_r(c_t).

If P_r(X)=sum_u p[r,u]*X^u and C[v,u] is the child moment table for c_t, this becomes

    Z[r,s] = P_r(n)*h^s - sum_{v=0}^{s-1} sum_{u=1}^{r+1}
                 binom(s,v)*p[r,u]*C[v,u].
    Z[r,0] = P_r(n).

All required child indices satisfy v+u <= (s-1)+(r+1)=r+s<=D: the triangular family is closed under the reciprocal step. Recover the original moments by expanding (Ai+B+z_i)^s:

    F[r,s] = sum_{t=0}^s sum_{j=0}^{s-t}
             binom(s,t)*binom(s-t,j)*A^j*B^(s-t-j)*Z[r+j,t].

Again all indices have total degree <=D. Empty child moments vanish. These formulas are valid over the integers with rational power-sum coefficients, hence modulo p whenever the denominators are invertible. The reciprocal step is established floor-sum/lattice-point mathematics; this package claims neither mathematical priority nor a new asymptotic floor-sum algorithm. Related literature: Counting All Lattice Rectangles in the Square Grid in Near-Linear Time, MFCS 2026, https://drops.dagstuhl.de/storage/00lipics/lipics-vol386-mfcs2026/html/LIPIcs.MFCS.2026.26/LIPIcs.MFCS.2026.26.html .

## Circuit

The inherited integer domain is 0<=a,b<p, 0<n<p, 0<m<=floor(p/2), 1<=depth<=1024; see PHASE13V.md. The sentinel (0,0,0,1) makes terminated layers contribute zero. An insufficient budget sets completion=0 and suppresses all output copies. The program's degree/budget limits are implementation limits. The circuit creates a public DAG of additions, subtractions, variable multiplications and public-constant multiplications. It shares powers and common subexpressions, folds public constants and uses cyclic bit rotations with controlled modular additions. Public-constant multiplication uses the signed shorter residue and its public set bits, not private data-dependent branches. Variable multiplication processes all w bits. Inputs, constants, dual rails and scratch are verified before a second XOR-oracle invocation restores the complete state. All gate operations execute as Fredkin truth-table swaps (NOT and CNOT one each, Toffoli three). No hardware energy measurements are made.

## Resource accounting

Output table length L=(D+1)(D+2)/2. Each layer has O(D^4) scalar terms across the full triangular table (a loose upper bound); the public DAG uses O(d D^4) field operations and retained words. With inherited schoolbook modular arithmetic, O(d D^4 w^2) Fredkin gates and O(d D^4 w) logical bits are upper bounds, excluding host memory and templates. A generic variable product costs w*(79w-40) Fredkin gates, except squaring saves 4w via coincident control handling; both are repeated during cleanup. Each modular add/sub DAG node costs 74w-40 gates in one direction, including the operand copy. A constant multiply costs popcount(min(c,p-c))*(75w-40) gates in one direction; all these operations are reversed for cleanup. Two zero tests plus flag and L controlled word copies cost (16+3L)w-5 gates. The inherited integer and transfer counts are 2d*(490w^2+588w+71) and 2(d-1)*(26w-2). The verifier checks those counts, sum of stages and fixed resources across distinct inputs sharing w,D,d. Actual contraction counts and logical memory are recorded, not a claim of optimality.

## Reproduce

Requires Python 3, C++17, GMP headers and libraries. Run `./build.sh`, then `python3 verify.py small`. The full-width modes `python3 verify.py full3` and `python3 verify.py full4` test a two-layer nontrivial shifted sequence and a one-layer affine sequence respectively; both have independent exact integer closed-form references. Receipts distinguish completed tests from incomplete budgets. Public degree is capped at eight; it has been tested at intermediate widths, not at full width. Generic raw-field dual observation still needs restricted powers, signed-offset handling and orchestration of the multiple floor queries. This is not a completed general observer or decoder. Public GitHub was not modified.
