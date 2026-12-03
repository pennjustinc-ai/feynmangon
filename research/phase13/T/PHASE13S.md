# Phase 13S — Shared-window reversible polynomial generation

Independent research extension of Feynmangon v0.1.0, continuing Phase 13R. This package uses the inherited public geometry, chart compiler, signed accumulator and conventional decoder, and a new C++ gate interpreter with fixed-window multiplication and a shared reversible table. The original GitHub repository is unchanged. Build and reproduce with `./build.sh` (Python 3.10+, C++17 compiler, GMP/GMPXX development libraries). The script runs six separate verification batches then combines their receipts. It may take over a minute. No binaries or generated gate templates are required in the distribution. Do not run Python with `-O` because verification uses assertions.

## 1. Scope

For the full Feynmangon modulus N (1268 address bits), use p=2^1279-1. For one structured coefficient event at address a with signed increment d, the Phase 13R chart generates a label x and weight z_0. It computes z_j=z_(j-1)*x mod p for j=1,...,r-1, r=2k, then accumulates d*z_j into the corresponding persistent measurement register. It uncomputes the ladder and chart before the next event. All inputs are retained. The full inverse reverses events, restoring every rail. Phase 13S changes only the ladder multiplication, not the measured information or mathematical recovery guarantee. The raw stencil recognizer and decoder remain conventional host algorithms. The generic raw dual evaluator is not compiled. Public constants and static wire maps are not charged as rail state; host memory and program storage are excluded. No physical energy, GPU, hardware speed or priority claim.

## 2. Shared reversible table and fixed-window multiplication

Choose public window size b=2,3,4. Create a table T_v=v*x mod p for v=0,...,2^b-1. T_0 is a clean word, T_1 aliases the already generated label x. For v=2,...,2^b-1, copy T_(v-1) to a clean word using w CNOTs, then add x with the inherited compact canonical Mersenne adder. Every entry is canonical, including the case x=0. This table is built once per event, shared across all r-1 forward products and their inverse cleanup, then reversed to restore every extra word. Table values are not read or computed by the host.

To multiply previous moment z by x, partition the w-bit canonical residue z into consecutive low-to-high windows. For a window of length l at offset s, let v be its binary value. The contribution is 2^s*T_v mod p. A binary tournament of controlled swaps routes T_v into T_0. At level j, swap the first words of each pair of blocks of size 2^j in the first 2^l entries, controlled by bit j of the window. After level j, the first entry in each group of 2^(j+1) words is the selected entry for that group's low j+1 selector bits; induction establishes selection at the top. Each logical controlled word swap uses 2w Fredkin gates, one swap for each true rail and one for each complementary rail. Both rails are swapped, preserving dual-rail encoding. The full selection uses 2^l-1 word swaps and no branch based on private data. Copy the selected word into the existing mask with a cyclic bit rotation (w CNOTs), add the mask to the target moment modulo p, uncopy the mask and reverse all tournament levels. The cyclic rotation is correct since 2^w=1 mod p. Target accumulation starts at zero for forward ladder generation and uses the inverse adder in reverse window order for cleanup. No private table lookup, host-supplied power or host-computed product occurs. Full-width windows use all w bits of z, including partial final windows; the inherited bitwise baseline instead uses nb=1268 bits of x as the multiplier. Both compute the same product. Window 1 explicitly uses the Phase 13R path. The whole schedule depends on public widths, r and event count, not private values. Inactive Fredkin swaps still count as executed.

## 3. Exact resource formulas

With width w, inherited adder cost C_add=73w-40 and masked per-bit MAC cost C_mac=79w-40, a window of actual length l costs

    C_window(l)=C_add + [4*(2^l-1)+2]*w.

The coefficient 4 accounts for routing and unrouting two rails per bit, and 2 for copying and uncopying the rotated mask. Thus one multiplication costs sum_{s=0,b,2b,...<w} C_window(min(b,w-s)). The table build and cleanup cost per event is 2*(2^b-2)*(C_add+w). Additional logical bits are (2^b-1)*w (the label aliases entry one; entry zero is additional). The forward observation gate count for e events, r registers, signed increment width d_bits, and unchanged chart gate count C_chart is

    C_total = C_chart + 2*e*(r-1)*C_product
              + 2*e*(2^b-2)*(C_add+w) + e*r*d_bits*C_mac.

Here C_product includes all window selection, copy and addition costs, and the factor 2 accounts for uncomputing all moment products. For baseline window 1 use C_product=nb*C_mac and zero table cost. The optimized circuit remains O(w^2) per full-width multiplication for a fixed b: the improvement is a constant-factor gate reduction, not a change in asymptotic bit complexity. Table space grows exponentially with b. The implementation allows only b=1..4; no claim is made about global optimum among reversible multiplication architectures. This is an application of familiar fixed-window multiplication and controlled multiplexing, not a claim of inventing either technique.

## 4. Executed full-width results

The archived raw four-point stencil from Phase 13P is recognized by the inherited host identity using only raw address and signed-delta pairs. The host then supplies the four coefficient addresses/increments; no archived weight operands are used. Three matched full-stream executions (one per window) begin at the same zero measurement state and retain the same original inputs. All output residues match independent Python modular powers and the archived SHA-256 digest `ea5af55adb80c6e6a64611878ae361cd4916f437dfa7c18d047839ac5d176b33`; all four coefficients recover correctly and every rail restores exactly. Same host CPU and optimized C++ build; times are single runs, not averages or hardware speeds.

| Resource | Bitwise baseline | 3-bit window | 4-bit window |
|---|---:|---:|---:|
| Forward gates | 8,383,569,664 | 4,363,651,432 | 4,313,434,560 |
| Forward+inverse | 16,767,139,328 | 8,727,302,864 | 8,626,869,120 |
| Power ladder gates | 7,171,879,008 | 3,147,419,688 | 3,091,148,032 |
| Table build/cleanup gates | 0 | 4,541,088 | 10,595,872 |
| Chart gates | 1,198,762,528 | 1,198,762,528 | 1,198,762,528 |
| Accumulation gates | 12,928,128 | 12,928,128 | 12,928,128 |
| Logical bits | 54,549 | 63,502 | 73,734 |
| Simulated rails | 109,100 | 127,006 | 147,470 |
| Forward stage time (s) | 13.0064 | 7.4076 | 6.6577 |
| Runner wall (s) | 25.8474 | 14.6736 | 13.7063 |

Window 3 reduces forward gates by 47.950%, window 4 by 48.549%. Window 3 requires 8,953 extra bits, window 4 requires 19,185. Window 4 wins gate count among the two tested full streams; window 3 is the recommended lower-memory compromise, not a claimed universal optimum. The 4-bit gate count is only ~1.15% lower than 3-bit despite 10,232 more logical bits. The persistent measurement state remains 10,232 bits; all extra table/working memory is clean after every event. No theoretical lower bound on circuit cost is established. Stage timings exclude host template generation, recognizer and decoder; runner wall includes launch, parsing, forward/inverse and readout. Receipts record separate decoder time. Chart/accumulation remain unchanged, so even eliminating the ladder entirely would not eliminate their costs.

## 5. Verification and limitations

The completed batches report 2,705 verification units and 38,193,856,404 executed Fredkin operations including inverses. These units are heterogeneous: 2,680 small-cycle observation events (all addresses on 170,170,330 cycles across four window sizes, with randomized signed increments including zero and nonzero initial registers); four full-width maximum-address most-negative signed updates with nonzero initial measurement state, one per window size; twelve archived full-stream events across three implementations; three hash checks; three decoded-state checks; and three rejection checks (unsupported width, invalid address, invalid signed increment). Small-cycle event batches compare end states to independent arithmetic, read out every chart label/weight, and check clean scratch after each event. Final measurement state is compared rather than read after every event. Full reversal checks the entire rail array. Exact gate-count formulas are asserted for every run. All reported executions completed. Individual receipts and combined receipt provide auditable counts and timings. The 2-bit window is tested at full width for the boundary event, not for the archived full stream. No test establishes an efficient arbitrary raw-field reversible observer or a reversible decoder. The next target is a reversible weighted Euclidean primitive for the generic dual evaluator, or a reversible multiplication design with still lower work and gate cost.
