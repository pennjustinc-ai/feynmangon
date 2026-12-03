# Phase 13V — Continuous reversible floor recursion

## Scope and result

One CPU Fredkin interpreter now receives only four original integer parameters `(n,a,b,m)` and a public fixed recurrence budget `d`. It generates the entire integer history inside the same machine, contracts the degree-two moments, copies the result and completion flag, uncomputes the moment DAG, and uncomputes the history. No intermediate integer or moment values are supplied by the host. Public constants, gate scheduling, parsing and independent verification are host-side. This is a gate simulation, not physical hardware. Generic high-degree dual-weight generation and decoding remain unimplemented.

The output is `(done,6 F01 mod p,6 F11 mod p,6 F02 mod p)`, with p=2^w-1 and `F01=sum y_i`, `F11=sum i*y_i`, `F02=sum y_i^2`, `y_i=floor((a*i+b)/m)` for 0<=i<n. The multiplier six is inherited from Phase 13U. At full width w=1279 it is invertible modulo p; the circuit does not execute unscaling. The outputs are residues, not unrestricted exact integers. The initial output words and completion flag are zero; the oracle XORs into them and is self-inverse with inputs retained.

## Domain and recurrence

Restrict all four input integers to [0,p), n>0, 0<m<=floor(p/2), and public 1<=d<=1024. This conservative restriction ensures every intermediate integer transferred to a field word fits a canonical residue. It includes the full Feynmangon test cases. Compute

    A,ar=divmod(a,m); B,br=divmod(b,m)
    h=floor((ar*(n-1)+br)/m)
    b'=m-br+ar-1.

For a genuine nonempty parent, h<n, and if h>0 then 0<ar<m, 0<=b'<=2m-2<p. Thus the successor `(h,m,b',ar)` is within the domain. If h=0, transfer `(0,0,0,1)` instead, using a gate-computed zero test. This sentinel has A=B=h=0, ar=br=0; although n-1 wraps in the integer circuit, multiplication by ar=0 produces zero and the sentinel remains fixed. The polynomial contraction of a sentinel and a zero child is zero. Padded layers therefore have no effect on the valid result.

The budget must be sufficient for a genuine terminal layer with h=0, not merely for its predecessor. Test the final h inside the circuit; XOR its zero indicator into the completion flag and conditionally copy all three results only when done=1. If done=0 the three initially-zero output words remain zero. There is no host-side branch based on recurrence data, and fixed (w,d) determines the gate schedule. The program's 1024 limit is a supported budget cap, not a universal sufficient depth theorem.

The degree-two backward identities and six-scaled normalization are proved in PHASE13U.md. The forward pass retains six integer floor outputs per layer (including the extra high offset bit) and four input words per layer. Reusable integer scratch and polynomial scratch are separate. The transfer is an XOR oracle, so invoking it again clears the successor. The machine reverses the integer stages only after the polynomial DAG has been uncomputed.

## Exact resource formulas

Let w be arithmetic width and d the fixed public depth. In the forward XOR oracle (which already computes and uncomputes internal history):

    G_integer = 2 d (490 w^2 + 588 w + 71)
    G_contract = d (1896 w^2 + 2742 w - 2000) + 25 w - 5
    G_transfer = 2 (d-1) (26 w - 2)
    G_total = G_integer + G_contract + G_transfer
    M_logical = (48 d + 35) w + d + 14
    M_rails = 2 M_logical + 2

The contraction count includes two zero tests (8w-3 gates each), one flag copy, and three controlled result copies (9w gates). Each transfer uses two zero tests, w copied height bits, three controlled word copies, and four single-gate toggles. The same oracle repeated restores all rails, doubling G_total. These formulas count the implementation, not optimal resources; the mapped templates and host memory are excluded. Because the scratch allocations and DAG are fixed, padding costs the same as genuine layers at the same budget. The contraction retains all intermediate words until uncomputation.

## Reproduction

Requires Python 3, g++ and GMP headers/libraries. Run `./build.sh`, then `python3 verify.py small`, `python3 verify.py two`, `python3 verify.py short`, and `python3 verify.py padded` separately. The direct small-width sums and independent full-width closed forms verify results; the conventional recurrence only determines expected completion and public test budgets in the verifier. The interpreter never receives that history. Every case checks output, fixed-count formulas, unchanged inputs, zero scratch, dual rails, and exact restoration by repeating the XOR oracle. The three full-width experiments include a two-layer nontrivial sequence of n=N/5 entries, the same sequence with insufficient budget, and an affine sequence with extra padded layer. The original combined full-width run timed out after two passing cases; separate completed runs are counted instead. `receipt.json` aggregates the four completed receipts, which are also supplied individually.

## Next steps

Generalize the triangular mixed-moment table to higher degrees, reduce retained intermediates, and handle signed offsets and wider moduli. Then connect restricted power sums and the generic dual evaluator. Full-depth complexity and practical simulation feasibility still require investigation. No new GPU execution, physical advantage or priority claim is made.
