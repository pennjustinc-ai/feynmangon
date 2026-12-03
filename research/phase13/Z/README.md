# Phase 13Z — Geometry-compiled Euclidean integer history

## Scope and provenance

Extends Phase 13Y using its actual public geometry (archived `geometry13Y.json`) and Fredkin truth-table machine (`machine.hpp`, extracted from Phase 13Y `specialized.cpp`). This implements the integer history generation and cleanup, not the polynomial contraction circuit or complete dual observer. No host-derived private intermediate arithmetic values enter the gate machine. Public constants, initial public n, a, b, m and the private cutoff are loaded initially. The host compiles a fixed schedule from the public parameters and budget. The simulator uses ordinary CPU instructions to execute Fredkin gates, not physical reversible hardware.

## Mathematical specialization

For public positive m and nonnegative a, let A=a//m and ar=a%m, both public. The first state is n and shifted b'=b+m-c, for public 0<n<=m, 0<=b<m and 0<=c<=m. At each active layer:

    B,br = divmod(b',m)
    h = (ar*(n-1)+br)//m
    next(n,a,b',m) = (h,m,m+ar-1-br,ar)  if h>0.

Since n<=m, 0<=h<=ar and next b'<=m+ar-1. The public Euclidean chain terminates at ar=0; the private history may terminate earlier. For padding, when h=0 set next n=b'=0, keep the public chain (a,m) instead of replacing it with (0,1). Use max(n-1,0) in the height computation. An inactive row yields B=br=h=0 and next n=b'=0. All polynomial moments of an empty sequence are zero; thus the generalized contraction works with these inactive rows as well. A short budget may leave a nonzero last h. This prototype reports that through host verification of the final height, not a compiled completion flag.

Let nw=bits(n_bound), mw=bits(m), bw=max(bits(b_bound),mw), hw=bits(ar), qb=bits(b_bound//m), pw=max(bits(ar*(n_bound-1)+m-1),mw,nw), tw=bits(m+ar-1), with bits(0)=1. Public bounds propagate as n_bound=ar and b_bound=m+ar-1. The initial b_bound=b+m. All widths, the quotient bit count, and the constant multiplier bit pattern are public and independent of the cutoff.

## Reversible circuits

`ConstDiv` makes a reversible XOR-output quotient/remainder oracle with public divisor D, dividend width V, quotient width Q. For i=Q-1,...,0, compare the high slice of the residual with D, conditionally subtract D from that slice, retain the quotient bit. Low bits of the residual do not participate because subtraction is of D*2^i. If D does not fit in the high slice, the comparison would always be false, so the stage is omitted publicly. Copy quotient and optional remainder and reverse the sequence. The initial development test detected a truncated-divisor comparison bug; the public skip condition corrected it, and all reported cases use the corrected circuit.

A selected constant divisor mask is constructed with CNOTs only at set bits of D, then cleared. The remaining integer product ar*max(n-1,0) is a fixed sequence of reversible shift-adds using the set bits of public ar. No variable-width schedule, step omission or loop termination is based on private values. Each layer is a clean XOR-output oracle for B,br,h,next b; its work registers are restored. Transfer copies h and next b to the next row. Reverse the order of layer calls and transfers to uncompute the complete history. All recorded cases check every scratch rail after the forward pass, every output against the independent Python recurrence, and every rail after inverse execution. The public slope quotient A and slope remainder ar are not computed by gates. They are compiler constants.

For the implemented constant divider, when R remainder bits are copied,

    Gdiv(V,Q,D,R)=2V+Q+R+sum_{0<=i<Q, bits(D)<=V-i}(44(V-i)+6+4popcount(D)).

The exact layer count is independently derived in `verify.py` (including normalization, product, height, offset and scratch cleanup). Each layer allocates its own scratch for simplicity; scratch sharing is not implemented. Reported memory includes public constant registers, input, history and all allocated scratch, but excludes host gate schedule storage, machine metadata and physical layout.

## Geometry projection

For the nine actual k=4 restricted evaluation lanes, the public chain has 761 stages. The exact analytical compiled history count for all nine lanes is 570,740,605,546 gates for forward construction; 1,141,481,211,092 with history cleanup. Phase 13Y fixed-width integer cores projected 10,990,100,089,674 gates including cleanup, and tapered cores 3,723,968,994,570. The new projection includes transfer and offset gates while old projections omit these. Thus the ratios are conservative component comparisons, not end-to-end observer speedups. The 761-stage public schedules (including individual word widths, public A, ar, and counts) are in `receipt_geometry.json`.

`contract_check.py` uses ordinary modular arithmetic to contract the padded reference histories and reproduce all 72 archived Phase 13Y restricted residues. This verifies that the new padding convention preserves the polynomial results, but does not execute any polynomial gates. It is not a complete dual observer.

## Reproduction

Requires Python 3, C++17 compiler and GMP/GMPXX development libraries. Run `./build.sh`, `python3 verify.py small`, `python3 verify.py full`, `python3 verify.py geometry`, `python3 contract_check.py`, `python3 verify.py actual`. The actual 761-layer gate simulation is far more expensive than the prefix checks; timeout is 420 seconds in the Python harness. The suite reports executed forward/roundtrip gates separately from projections. Do not run Python with -O. No public repository changes, GPU tests, physical energy measurements, independent replication or mathematical priority claims.

## Completed verification results

2,752 gate cases, 7,475 layer checks, 2,663 complete and 89 incomplete histories. All output fields, resource formulas and full inverse states checked. Executed 129,954,270,238 Fredkin gates including inverse. The actual lane (offset zero, archived cutoff) executed all 761 layers continuously, 63,415,622,827 forward and 126,831,245,654 roundtrip gates, 14,278,796 allocated logical bits, in 177.00 seconds of CPU simulation. The active recurrence first reaches height zero at layer 758; the last three rows are inactive public padding. All scratch and inverse rails restored. The complete actual lane is a history-only experiment, not a full polynomial observer. No second full-depth lane executed. The other eight are projections and conventional arithmetic checks.

Public slope quotient and private offset quotient bounds are both at most four bits in 699 of 761 layers and both at most eight bits in 760. These are useful for future bounded-width polynomial contraction.
