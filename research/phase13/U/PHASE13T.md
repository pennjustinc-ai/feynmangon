# Phase 13T — Reversible variable division and Euclidean transposition

Independent extension of Feynmangon Phase 13S. `PHASE13S.md` is the archived predecessor specification. This is an executed CPU simulation of logical reversible gates, not a physical energy, speed, or quantum computation claim. Public GitHub v0.1.0 is unchanged. Requires C++17, GMP/GMPXX, Python 3.10+. Build and run `./build.sh` then `python verify.py` (assertions enabled). All operands in the new arithmetic circuit are unsigned; signed floor normalization and modular mixed-moment contraction are not compiled here.

## 1. Gate model

`euclid.cpp` implements the same dual-rail Fredkin truth table as previous phases: NOT uses a fixed-one control; CNOT uses one controlled swap of the target's complementary rails; Toffoli uses three Fredkin gates with a clean shared zero rail. The MAJ and UMA ripple-adder primitives follow the established Cuccaro et al. construction (https://arxiv.org/abs/quant-ph/0410184). Each is 5 Fredkin gates in this implementation; an in-place binary adder modulo 2^u is 10u. Both operands and the carry wire are restored except for the target sum. Subtraction executes the inverse schedule. The simulator directly executes each truth-table operation, counts it, and checks the rail representation, retained inputs and zeroed workspace. It does not substitute GMP arithmetic for the gate computation. GMP is used for parsing input, reading outputs and checking them; Python supplies independent integer references. Public index permutations are implemented by wire relabeling, not physical swaps or routing. Host scheduling, addressing and simulation overhead are not included as Fredkin gates.

## 2. Variable-divisor restoring division

Let v be the dividend width, w the divisor width. For d>0, start r=0 and scan a's bits high to low. Rotate the w+1 remainder wire labels by one (the previous high bit is zero by the invariant r<d), XOR the next dividend bit into the low bit, compute a quotient flag indicating 2r+a_bit>=d, and subtract d conditioned on that flag. The new remainder is in [0,d). Comparison uses the carry of R+~D+1, copied to the quotient flag before the MAJ chain is uncomputed. A clean mask holds the controlled divisor, then is erased after subtraction. Every step has a fixed schedule, including when its quotient bit is zero. Copy the quotient and low w remainder bits into caller outputs by XOR, undo every stage in reverse order, and clear the divisor copy. This is a compute-copy-uncompute oracle on all output bit patterns. The second application exactly restores the original machine.

For d=0 and v<=w the totalized convention is quotient 2^v-1, remainder a; no divide-by-zero branch is taken inside the gate sequence. Every comparison succeeds and controlled subtraction is zero. Wide (v>w) zero divisor is rejected before execution because the positive-divisor remainder bound is not valid there. Euclidean execution uses v=w. Valid positive divisors work for arbitrary v,w, including v=2w. Caller-provided output XOR targets may be nonzero.

Exact forward gate count including cleanup: each scan step costs 1 input CNOT + (12(w+1)+3) compare + 6w controlled-mask gates + 10(w+1) subtract =28w+26. Each of v steps is executed twice (compute and uncompute); copy dividend-derived outputs costs v+w, copy divisor in/out costs 2w. Thus

    G_div(w,v) = (56w+53)v + 3w
    M_div(w,v) = 3v+5w+4 logical bits
    Rails = 2 M_div + 2.

These formulas include the inputs, output registers and working memory, excluding host wire-index vectors, program and simulation memory. At w=v=1279: 91,678,720 forward gates, 10,236 logical bits. At v=2558: 183,353,603 forward gates, 14,073 bits. Both were executed and restored.

## 3. Fixed-budget Euclidean gcd oracle

For public depth D, retain only the D generated remainder words. Compute R_(i+2)=R_i mod R_(i+1) if the latter is nonzero, else zero. The division oracle is reused; its quotient is not copied out, and its remainder-copy stage is enabled by a reversible nonzero test. This yields a fixed-size recurrence, padded with zeros following termination. It never stores a quotient history. After D stages, the output is XORed with each R_i for which R_(i+1)=0 (i=0..D). If the last remainder is zero this gives the gcd; all later terms are zero. Otherwise the gcd output is zero and completion flag is zero. Copy the completion flag, then uncompute the D stages. The public-depth schedule does not branch on secret data. The all-zero input yields gcd 0 and done=1. A sufficient generic depth is 2w, since every two positive-divisor Euclidean steps reduce the active positive remainder by at least a factor of two, with possible initial swap. More precisely, the first pair starting with b>0 yields the second remainder below b/2 (or termination). The full 2w-depth schedule at 1279 bits was NOT executed; small exhaustive tests use 2w, and full-width runs use short public budgets, including an intentionally unfinished case.

A zero-test (negate input, build AND chain, copy result, uncompute) costs 8w-3 gates. A remainder-only enabled division replaces the v quotient copies and w remainder CNOTs by 3w gates; v=w, hence net +w. Each Euclidean stage costs G_div(w,w)+17w-4, including both zero tests and flag flips. The complete clean oracle costs

    G_euc(w,D) = 2D*(G_div(w,w)+17w-4)+(D+1)*(19w-6)+16w-5
    M_euc(w,D) = (D+8)w+6.

The full-width depth-four case consumes 733,745,606 forward gates and 15,354 logical bits. Depth-six consumes 1,100,596,032 forward gates and 17,912 bits. Three complete full-width gcds and one budget-exhaustion result are verified. This is a clean fixed-budget gcd oracle, not a fast asymptotically optimized Euclid circuit. Fixed depth with generic 2w yields O(w^3) gates and O(w^2) logical memory. Host validation does not select execution branches in the oracle.

## 4. Reversible integer parameter generation for the Phase 13O floor recurrence

The inherited Phase 13O evaluator (`floor_fast.cpp` in that package) first computes for n>0,m>0:

    A,a0 = divmod(a,m)
    B,b0 = divmod(b,m)
    h = floor((a0*(n-1)+b0)/m)
    bnext = m-b0+a0-1.

When h>0 the child parameters are (h,m,bnext,a0). If h=0 no child is needed. The current oracle accepts n,a,b,m all unsigned w-bit integers with n,m>0. It constructs the two normalization divisions, n-1, the exact 2w-bit product and sum, the wide division for h, and the next offset using only reversible gates. The product uses a fixed controlled shift-add schedule, and all intermediate registers are uncomputed after copying the six output quantities. The outputs A,B,a0,b0,h have width w; bnext has w+1 bits. Since a0,b0<m, h<=n-1, so the high quotient bits are zero (checked), and bnext>=0. The oracle is self-inverse on the outputs by XOR. n=0 and m=0 are rejected in this interface; handling inactive recurrence layers and signed original parameters is future work. Host input validation is not counted as reversible arithmetic.

The exact forward gate count is

    G_floor(w) = 490w^2 + 588w + 71
    M_floor(w) = 34w+15.

Breakdown: four narrow division oracles and two wide division oracles cost 448w^2+442w; product generation and cleanup cost 42w^2+10w; constructing and undoing n-1 costs 22w+4; adding and undoing b0 costs 44w; constructing and undoing bnext costs 64w+66; output copies cost 6w+1. At 1279 bits: 802,314,213 forward gates, 43,501 logical bits, 87,004 rails. This is one integer transposition, NOT an entire weighted floor sum or arbitrary raw-field update. The modular mixed-moment backward contraction, polynomial powers, and clean history management of a full floor recursion remain outside this circuit.

Two full-width argument sequences are taken from actual Phase 13O k=4 geometry: its public precomputation v=0 and its restricted power-sum upper call v=0 for the raw address 123, zero shift. `verify.py` reconstructs these from the exact N and public A,B orbit formulas, and passes the six gate-derived results to the next invocation for three levels of each. The host chains calls, so this is not a single continuous reversible floor recurrence. Three additional full-width boundary layers were tested. No per-layer quotient or product is precomputed by the caller. All nine full-width layers used exactly the same gate schedule and counts. The reference arithmetic verifies every output.

## 5. Verification

`receipt.json` contains 5,450 heterogeneous verification units and 21,926,457,180 executed Fredkin operations (forward and inverse). 1,364 exhaustive division cases (widths 1..5), 240 random wide/XOR cases, 340 exhaustive padded gcds, 100 random budgeted gcds, 3,284 exhaustive floor-layer cases (widths 1..3), 100 random floor layers, six full-width divisions, four full-width gcds, six actual geometry floor layers, three full-width floor boundary layers, three invalid-input rejection checks. Each valid run verifies expected outputs, exact gate count, logical bit count, clean scratch, preserved operands, and restoration of the complete machine by repeating the oracle. Receipt timing is the entire forward and inverse gate simulation, including readouts/checks; single cases are not a statistical benchmark. Total verification time 17.243 seconds on the test CPU. No new GPU experiment, no physical hardware resource measurement or scientific priority claim. The mathematical building blocks are established techniques.

Next: reversible storage of complete floor-transposition histories with inactive padding and signed normalization, and the mixed-moment finite-field backward contraction (Phase 13O factorized recurrence). Then a gate-produced arbitrary raw measurement vector can be compared with the existing reference and used in the original reversible accumulation pipeline. Neither this nor reversible decoding has been completed in this package.
