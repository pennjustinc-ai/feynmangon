# Phase 13Y — Fixed-geometry reversible prefix evaluation

## Scope

Extends the actual Phase 13X Fredkin interpreter with a single runtime floor recurrence for fixed public `(n,a,b,m)`. The only varying data input is cutoff `c`; recurrence budget and maximum power J are public. The public baseline is computed outside the reversible runtime, not from any private input. It is trusted and must be verified at setup. This is a component of the Phase 13O dual observer, not a complete generic raw observer.

## Identity and circuit

Let b0=b mod m and `P_j(n)=sum_{0<=i<n} i^j`. Precompute

    K_j=P_j(n)+F_{j,1}(n,a,b0,m) mod p.

For 0<=c<=m, `1[(ai+b) mod m<c]=1+floor((ai+b0)/m)-floor((ai+b0+m-c)/m)`, so

    R_j(c)=K_j-F_{j,1}(n,a,b0+m-c,m) mod p.

The offset b0 is normalized at public setup, including negative public b. The private c is used inside the circuit to construct b0+m-c, execute one continuous fixed-budget integer recurrence, contract only live polynomial dependencies, subtract from the public baseline, conditionally copy results, then uncompute everything. The completion flag is 1 precisely when the shifted recurrence terminates within the public budget. Insufficient budget suppresses results. The original inputs, public constants, dual rails and clean workspace are verified; a second XOR oracle invocation restores the complete machine. The gate scheduler depends on public parameters and budget, not c. Domain: 0<n<p, 0<=a<p, 0<m<=floor(p/2), 0<=b0<m, 0<=c<=m, p=2^w-1, 0<=J<=7, denominators invertible, d<=1024. Public baseline is canonical mod p. Outputs are modular residues.

Exact integer-core, transfer, offset counts in this implementation:

    G_I=2d(490w^2+588w+71)
    G_T=2(d-1)(26w-2)
    G_O=42w
    G_total=G_I+G_T+G_O+G_contraction.

The contraction includes the output copy and cleanup, and is counted during execution. The single branch and dependency pruning reduce runtime work, but allocation of dead DAG registers is still included. Host program storage and mapped gate templates are not counted as logical wires.

## Tests

`receipt_small.json` records 513 gate cases (475 completed, 38 incomplete) at widths 3,5,7,17,31 and powers through seven. Public baselines and expected answers are independently calculated by explicit sums, including negative public offsets normalized before input, both cutoff boundaries, and excess budgets. `receipt_full.json` records one executed 1279-bit, degree-one, two-layer query; it reproduces the archived Phase 13X full1 answer exactly (equivalent normalized public offset). The archived timing is not a matched current-run comparison. `receipt.json` summarizes these tests. 38,529,773,138 total executed simulated Fredkin gates across the completed verification cases, including inverse. The standalone exploratory smoke execution is not counted.

## Actual geometry and resource blocker

`verify.py geometry` reconstructs the Phase 13O public regular-block geometry for k=4 using the inherited Deterministic chart. There are nine public offset lanes, eight residues per lane. The raw address 123 determines a cutoff. The cached-baseline formula agrees with the Phase 13O-style two-sum GMP reference in all 72 residues; an independent Python weighted-floor implementation checks the first shifted lane. This is conventional exact computation, not a full-depth gate experiment. It is not a full raw update: tail terms, eta combinations and multiple translated dual evaluations are still needed. Actual shifted depths are 758--759; public Euclidean chain has 761 layers. Since the Euclidean modulus sequence depends only on public a,m, we can bound the runtime depth without inspecting the cutoff. For a fixed public schedule use 761 layers, not the observed cutoff-dependent depths.

### Proposed variable-width integer cores

At every active layer n<=m (true initially for regular blocks). With ar=a mod m and br=b mod m, h=floor((ar(n-1)+br)/m)<=ar. Thus child n<=child m=ar, child a=m, and child b=m-br+ar-1<=m+ar-1. The next input width can be selected entirely from these public bounds, with minimum width two; padded terminal states fit too. The included taper function computes the public width schedule: 1259 bits initially, 2 at the final layer. Applying the *existing* Floor core formula at these local widths, forward integer cores plus cleanup for nine lanes project 10,990,100,089,674 gates at fixed width 1279 versus 3,723,968,994,570 for tapered widths (2.95x fewer). This is an analytic component estimate only. No variable-width circuit embedding, transfer, output extension, flag overhead or polynomial contraction is included. The latter still uses the 1279-bit observation modulus. The tapered circuit has NOT been executed or compiled. The full-depth actual geometric gate evaluation remains infeasible for the present interpreter and has not been attempted. The true full cost is larger than the quoted integer component.

## Reproduce

Requires Python 3, a C++17 compiler, GMP headers and libraries. Run `./build.sh`, then `python3 verify.py small`, `python3 verify.py full`, `python3 verify.py geometry`. Run without Python -O. `specialized.cpp` is the actual adapted Phase 13X source; no previous package needed to build. `floor_fast.cpp`, `deterministic.py`, `observe.py` and `compact.py` are inherited reference code. The full-width gate execution takes tens of seconds; the actual geometry conventional check takes several seconds. Receipts reflect completed runs. No hardware, physical-energy, independent-replication or novelty claims are made. The public repository is unchanged.
