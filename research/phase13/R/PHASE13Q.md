# Phase 13Q — Width-sensitive reversible modular accumulation

Research extension of Feynmangon v0.1.0; continues Phase 13P. No GitHub mutation, hardware execution, energy measurement, independent replication or mathematical priority claim. The new arithmetic is a logical gate circuit executed on a conventional CPU. The inherited measurement-weight evaluator and decoder remain conventional host software.

## Reproduce

Python 3.10+, C++17 and GMP development headers/libraries are required. In this directory:

```sh
for f in signed_runner reference_runner floor_fast roots; do
  g++ -O3 -std=c++17 "$f.cpp" -lgmpxx -lgmp -o "$f"
done
python verify.py
```

Run Python without `-O`. `verify.py` regenerates the templates and receipt. `compact.py` is the new adder compiler, `signed_runner.cpp` is the width-sensitive interpreter, and `reference_circuit.py` and `reference_runner.cpp` are the unchanged 13P reference. `phase13p_stream_receipt.json` contains the original four raw-event weights and expected state. The inherited observation engine is included for decoding. `PHASE13P.md` describes the original circuit and access model. Generated executables and gate templates are intentionally excluded; the package is source-reproducible. To check archive integrity before rerunning the tests, run `sha256sum -c SHA256SUMS`.

## 1. Clean compact adder

Let w>=2 and p=2^w-1. External inputs X,Y are canonical residues 0<=X,Y<p. The oracle additionally permits Y=p when X<p, which is needed when complementing zero. Let Z be a separate w-bit XOR target. We compute a clean XOR oracle for (X+Y) mod p while temporarily modifying X, then restore X and Y. All gates are NOT, CNOT and Toffoli, mapped to the same dual-rail Fredkin truth tables as 13P (1, 1 and 3 Fredkins respectively).

First XOR Y into X so X contains propagates u_i=x_i XOR y_i. For c_0=0 compute each carry into a fresh zero ancilla:

    c_(i+1) = y_i XOR (y_i AND u_i) XOR (u_i AND c_i).

When u_i=0, x_i=y_i and this formula returns y_i; when u_i=1, the carry equals c_i. The first carry omits the c_0 gate. XOR each c_i into the corresponding propagate (except bit 0) to obtain the ordinary low sum in X. Retain c_w. Compute the increment-carry chain t_0=c_w, t_(i+1)=X_i AND t_i for i=0..w-2, **before** changing any of the low bits. XOR t_i into X_i. This folds the high carry because 2^w=1 mod p. On the allowed domain the ordinary sum is <=2p-1 and the folded sum is <=p, so no second overflow is possible. Compute the AND of the folded bits into a chain of w-1 scratch bits, copy each bit and the all-ones indicator by XOR into Z, then reverse the entire compute stage. This maps a folded p to canonical zero and preserves all operands and initial scratch. The gate list is reversible on all bit patterns, while its arithmetic interpretation is restricted to the stated domain.

To turn this oracle into an in-place modular adder, compute into zero Z, swap X and Z, complement Y to p-Y, invoke the same XOR oracle, and restore Y. The XOR now clears old X in Z. Thus (X,Y,0)->((X+Y) mod p,Y,0), with clean scratch. Reverse the list for subtraction. No host computes a modular arithmetic result used by the circuit.

Memory: w carry bits, w-1 folding-carry bits, w-1 all-ones-chain bits, and w-bit Z. There are 4w-2 scratch bits in addition to two w-bit input words, hence 6w-2 logical wires. In the oracle compute portion there are 4w-1 CNOTs and 4w-3 Toffolis; copy adds 2w CNOTs and reverse restores the workspace. Two oracles, 3w CNOTs to swap the words, and 2w NOTs for complement/uncomplement give:

    NOT       = 2w
    CNOT      = 23w-4
    Toffoli   = 16w-12
    logical gates = 41w-16
    Fredkin gates = 73w-40.

At w=1279 the optimized adder executes 93,327 Fredkins and uses 7,672 logical bits (5,114 clean scratch) instead of the reference's 103,587 Fredkins and 11,511 logical bits (8,953 clean scratch). This is not a proof of minimum gate or scratch count.

## 2. Signed bounded-width accumulation

Let b be a declared signed two's-complement width with 1<=b<=w. Accept exactly -2^(b-1)<=d<2^(b-1). Retain the b-bit input encoding d_i. For each i from 0 to b-1 compute a masked, rotated copy of the canonical weight a:

    Y_l = d_i AND a_((l-i) mod w).

For i<b-1, apply the compact adder to S,Y; for the last (sign) bit apply its inverse. Uncompute Y. Every stage executes, irrespective of the actual bit value; the gate schedule depends on public b but does not skip zero bits. Each rotation is static index selection, not a physical move with free routing. The signed identity d=sum_(i<b-1)d_i 2^i-d_(b-1)2^(b-1) and the modular rotation identity prove that the output is (S+a*d) mod p, with a,d unchanged and all scratch reset. Most-negative values do not require taking an absolute value or an extra magnitude bit. The inverse traverses stages in reverse order and reverses each stage's adder direction (sign stage becomes forward). The mask is computed and uncomputed on both forward and inverse paths.

Each stage costs 6w Fredkins for mask compute/uncompute plus 73w-40 for addition or subtraction. Forward gates per weight = b(79w-40); the inverse costs the same. Scratch is the w-bit mask and 4w-2 adder scratch, i.e. 5w-2. One multiply-accumulate needs 7w+b-2 logical bits for S,a,d and scratch. For r measurement registers and e retained input events, memory is (r+er+5)w+eb-2 logical bits. Rail counts are twice the logical bits plus two fixed/scratch control rails. This excludes host data, program templates, C++ containers, input addresses, decoder memory, and public geometry tables. These formulas concern this actual circuit, not minimum possible implementation resources. Full-width signed b=w covers only the signed range, not all canonical modular multipliers; the original full-width unsigned reference covers all canonical multipliers. When comparing b=w we compare on the common signed input subset, using the modular residue of d for the reference.

## 3. Executed verification

The C++ interpreter derives actual Fredkin triples from the template, checks all three indices are distinct, executes each controlled swap and counts it. GMP is used only for parsing inputs, representing independent expected values and checking outputs, not for simulated arithmetic. Every positive trial checks preserved operands, clean scratch and exact restoration of the entire rail array after running the actual inverse. For the same input values the independent Python modular formula is also checked for every multiplication output. Invalid signed width, increment overflow and noncanonical operands are rejected before execution. All gates, even those with zero controls, count toward the recorded execution total.

`receipt.json` records 1,244 exhaustive additions (w=2..5), 7,490 exhaustive signed multiply-accumulates (w=2..4, every signed width 1..w and every canonical accumulator/weight), 72 intermediate additions, 53 intermediate signed products, 73 full-width additions, 35 full-width signed products (b=1,4,8,16,32,64,1279; five tests per width), 15 matched original-circuit product tests, 5 invalid-input rejections, 2 optimized continuous-stream replays, 1 original-stream replay, 1 additional optimized stream execution for decoding, and 1 decoded state check. Total 8,992 heterogeneous verification units. Total 15,087,113,624 actually simulated Fredkin operations, including reversal: 1,710,648,638 in the optimized implementation and 13,376,464,986 in the reference. This total includes many repeated gates and reference operations, not 15 billion distinct gates.

## 4. Matched raw-stream experiment and measurement boundaries

Replay the exact four events (increments +7,-7,-7,+7) and eight weight vectors per event from the Phase 13P continuous-stream receipt. These weights were obtained by the original Phase 13O host dual evaluator in 13P; **this phase does not regenerate them**. The archived weights are supplied directly to each runner, with no coefficient descriptor provided. The original and new interpreters are built and executed on the same CPU, with the same measurement initialization and weight operands. The original uses canonical full-width modular multipliers; the new versions use signed b=4 and b=32. The 4-bit width is selected because these known increments fit in [-8,7]. No adaptive width selection algorithm is claimed.

All three replays reproduce every archived forward residue and the same SHA-256 (`ea5af55adb80c6e6a64611878ae361cd4916f437dfa7c18d047839ac5d176b33`, 160 little-endian bytes per residue), then reverse all gates and verify equality of every rail to its initial value. Each of the eight measurement words persists across the entire four-event stream, retaining all input operands, no machine reset between writes. An additional b=4 replay passes its actual gate-produced output to the inherited Phase 13O decoder, recovering all four original coefficients exactly. Host-side setup and decoder times are recorded separately. The readout/decoding and input loading are not gate-compiled or reversed. This is a component test, not a fully reversible observation pipeline.

| Stream case | Forward gates | Forward+inverse | Logical bits | Forward CPU s | Full runner wall s |
|---|---:|---:|---:|---:|---:|
| 13P reference | 4,553,690,208 | 9,107,380,416 | 66,508 | 5.41691 | 10.833030 |
| 13Q b=32 | 103,425,024 | 206,850,048 | 57,681 | 0.140283 | 0.287845 |
| 13Q b=4 | 12,928,128 | 25,856,256 | 57,569 | 0.0226958 | 0.056769 |

The stream timings are single matched replays, not medians or controlled hardware benchmarks. Individual signed-product timings are medians of five trials at each width. The runner's forward/reverse timers exclude initial host operand loading, template generation and mapping, final output checks, and process startup, but include stage scratch checks. Wall time includes the runner subprocess and I/O, not template generation or raw dual-weight calculation. The original archived weight-generation total was about 6.87 s, not measured anew; it should not be conflated with the new gate-only timing. Optimizing the raw weight generation remains important for total acquisition latency. The gate reduction does not establish a physical runtime, energy, thermodynamic, or routing advantage. No GPU experiment is performed.

## 5. Remaining research

- Compile and account for the dual-weight computation itself, rather than taking its outputs as supplied operands.
- Examine whether direct Fredkin word swaps, smaller carry workspaces or alternative adder designs further reduce the gate and memory cost; no minimum is claimed here.
- Investigate bounded-width streaming/replay and clean operand preparation without retaining an unbounded history. Input retention in this experiment is deliberate and is included in memory accounting.
- Compare a real backend using the same arithmetic trace, including setup, memory traffic and control overhead. Do not infer physical energy efficiency from the logical gate counts.
