# Time of a Taylor jet: floors, profile, optimisation

Sections 1 to 4 are the record of the author of the compiled kernels, measured
before review with a benchmark that reused one centre and one scale. Section 5 is
the review: what was corrected, the ten gate runs that count, and what is open.

---

## 1. Floor Derivation

All floors are evaluated by `benchmarks/primitives.jl` against in-process calibrated
hardware latency (`chain`) and AVX2 SIMD throughput (`ports`) bounds per ADR 0002.

### Headline case: `painleve1_jet30` (`u'' = 6u^2 + z`, order 30)

Recurrence for scaled coefficients $U_0, \dots, U_{30}$ with precomputed weights
$w_k = 6 R^2 / ((k+1)(k+2))$ and $z_k = 0$ for $k \ge 2$:
$$U_{k+2} = w_k \left(\sum_{j=0}^{k} U_j U_{k-j} + \frac{z_k}{6}\right), \qquad k = 0, \dots, 28.$$

- **Total operations (using symmetry of $U^2$).**
  For each $k \in \{0, \dots, 28\}$, the symmetric Cauchy square folds to
  $\lfloor k/2 \rfloor + 1$ products and $\lfloor k/2 \rfloor$ additions:
  $\sum_{k=0}^{28} (\lfloor k/2 \rfloor + 1) = 225$ products and $196$ additions.
  Of those 225 products, 196 fuse into multiply-adds and 29 start a sum.
  The 29 weight products $w_k (\cdot)$ fuse with $z_k$ at $k = 0, 1$ (2 fma + 27 mul).
  **Total:** `198 fma + 56 mul`.
  Calibrated SIMD throughput bound on this host (~0.0305–0.0315 ns/op):
  $198 \times 0.0315 + 56 \times 0.0305 \approx 7.9\text{ ns}$ (non-binding).
- **Longest dependency chain.**
  $U_{k+2}$ depends on $U_k$ through $2 U_0 U_k$ and the weight $w_k$.
  With $2 U_0 U_k$ added last into the pre-accumulated interior sum, each even step
  $k = 2, 4, \dots, 28$ (14 steps) adds 1 fma + 1 mul after $k = 0$ (1 mul + 1 fma):
  **Chain:** `15 fma + 15 mul`.
  Calibrated latency bound (~1.24 ns/fma, ~0.74 ns/mul):
  $15 \times 1.24 + 15 \times 0.74 \approx 29.0\text{–}29.8\text{ ns}$ (**chain binds**).
- **Audit conclusion on the existing floor.**
  The existing `painleve1_jet30` counts (`chain = (fma = 15, mul = 15)`,
  `total = (fma = 198, mul = 56)`) are exact for the recurrence and were **not raised**.
  It is a floor for the recurrence as written, not for every algorithm. With `w_k`
  distributed over the first product, `(2 w_k U_0) U_k + w_k S_k`, the path through
  `U_k` alone costs 15 fma + 1 mul, about 19 ns; the next term `U_1 U_{k-1}` then
  binds, and a schedule with unlimited units took 33 ns either way when simulated.
  Note also that memory traffic (450 scalar loads in pull order, or unit placement /
  output scaling / error checks) is excluded by ADR 0002's operation-count model.

### Registered generality cases (all derived by the same methodology)

| Case | Equation | Order | Chain ops | Total ops | Binding | Calibrated floor (ns) |
|---|---|---:|---|---|---|---:|
| `painleve1_jet10` | $u'' = 6u^2 + z$ | 10 | 5 fma, 5 mul | 18 fma, 16 mul | chain | 9.66–9.95 |
| `painleve1_jet30` | $u'' = 6u^2 + z$ | 30 | 15 fma, 15 mul | 198 fma, 56 mul | chain | 28.96–29.83 |
| `painleve1_jet60` | $u'' = 6u^2 + z$ | 60 | 30 fma, 30 mul | 843 fma, 116 mul | chain | 57.89–59.63 |
| `weierstrass_jet30` | $u'' = 6u^2$ | 30 | 14 fma, 16 mul | 196 fma, 58 mul | chain | 28.68–29.50 |
| `painleve2_jet30` | $u'' = 2u^3 + zu + \tfrac{1}{2}$ | 30 | 16 fma, 14 mul | 631 fma, 86 mul, 1 add | chain | 29.15–30.24 |
| `euler_top_jet30` | $u_1'=u_2 u_3,\ u_2'=-u_1 u_3,\ u_3'=-\tfrac{1}{3}u_1 u_2$ | 30 | 2 mul, 29 fma, 29 add | 1276 fma, 209 mul, 29 add | chain | 57.83–59.89 |
| `painleve4_jet30` | $u'' = \tfrac{u'^2}{2u} + \tfrac{3}{2}u^3 + 4zu^2 + 2(z^2-\tfrac{1}{2})u - \tfrac{2}{3u}$ | 30 | 1 div, 29 fma | 1287 fma, 173 mul, 1 div | ports/chain (~tie) | 39.12–40.40 |

---

## 2. Where the Time Went (Before vs After)

### Baseline substep breakdown (`painleve1_jet30` at `33e5d7e`, ~231–233 ns, 7.96× floor)

Measured by isolating substeps of `jet!` on the baseline implementation:

| Component | Baseline time (ns) | Share | Root cause |
|---|---:|---:|---|
| `locate` (germ/radius validation) | 7.9 | 3.4% | Branches + `isfinite` + tuple indexing |
| `set_lead!` (fill initial columns) | 10.8 | 4.7% | Per-column table writes |
| `balance!` (`first_units!` 2.5 + `place_lead!` 5.9 + `start_all!` 16.7 + `raise_units!` 2.0) | 26.1 | 11.3% | Generic `frexp`/`ldexp` (`shift`), unit propagation loop over tape, dynamic exponent shifts |
| `run!` (`rates` 2.0 + tape sweep 134.7) | 136.7 | 59.2% | Backward scalar `sqrcoeff` dot products with runtime split-length loops, non-vectorised reverse indexing, per-order `Lin` + `Sqr` node dispatch and table read/write |
| `output!` (unscale to result) | 14.7 | 6.4% | Scalar `shift` + `isfinite` loop, re-allocating/rebuilding view wrapper |
| Glue, GC root frame, ~14 `@noinline` barriers & `vzeroupper`s | ~34.8 | 15.1% | Type/call boundaries between `jet!` stages |
| **Total (`jet!`)** | **~231.0 (gate: 233.4)** | **100%** | **7.96× of 29.3 ns floor** |

### After substep breakdown (`painleve1_jet30` at `258e4b7`, ~66–69 ns, 2.31× floor)

Measured via standalone substep benchmarks and inspecting generated assembly of
`jet_fast_tile0!` (`973 lines`, `0 calls`, `19 spills`, `1 vzeroupper`, `0 fs:[0]` GC frame):

| Component | After time (ns) | Notes |
|---|---:|---|
| `jet!` outer dispatch & `ws.result` return | ~1.5 | Pre-built `ws.result`, direct leaf dispatch `jet_try_fast!` |
| Register `locate` + `place_and_start_fast!` + `rates` + `fgains` | ~5.0 | Branchless IEEE-754 `split_normal` bit ops, dead bound/col write elimination |
| Tile-0 register-resident AVX2 PUSH sweep (`k = 0..28`) | ~50.0 | Pure recurrence ~46 ns + ~4 ns from 19 remaining `hist` spills & `k = 1` `Lin` term |
| Overlapped zero-STLF 4-wide output (`vpor` + `vptest` finite check) | ~3.5 | Computed directly on YMM values before/alongside final write |
| `jet_fast_tile0!` leaf call prologue/epilogue | ~5.5 | Callee-saved regs + single `vzeroupper` |
| **Total (`jet!`)** | **~65.9 (gate: 67.0 / 68.9)** | **2.31× of 29.0 / 29.8 ns floor** |

---

## 3. What Was Tried and Measured Effects

All timings below are for `painleve1_jet30` unless otherwise noted (standalone microbench
or `PT_BENCHMARK_TRACE=1 scripts/gate benchmarks`).

1. **Static tape analysis (`analyze_tape`) + bounded-degree O(1) kernels + single-term output `Lin` gain fusion + `Sqr` factor-of-2 folding:**
   - Identifies dead columns (`needs_col`), polynomial degree bounds (`DEG_CAP = 3`, turning `z * u` and `z^2 * u` in Painlevé II/IV into O(1) ops instead of O(N) convolutions), fuses output `Lin` scalar gains (`FusedOut`), and folds `Sqr`'s `2` into `2 * fgain` for `k >= fold_two_k[i]`.
   - Cut `painleve2_jet30` and `painleve4_jet30` dramatically (e.g. Painlevé II `29.7× -> 5.3×` combined with PUSH).
2. **Backward 4-wide AVX2 `dot4` pull (`rev` / `vpermpd`) — ABANDONED:**
   - Measured **102–167 ns** on `painleve1_jet30`.
   - Reversing the second operand required extra `vpermpd` shuffles, horizontal reduction every order, and suffered 32B-load-after-8B-store (STLF) stalls on newly written $U_k$.
3. **Memory-backed right-looking AVX2 PUSH — KEPT FOR LARGE TAPES, TOO SLOW FOR SMALL TAPES:**
   - Measured **145–210 ns** on `painleve1_jet30`.
   - Accumulating into an L1 buffer `acc[k..M]` every step incurs read-modify-write latency and misaligned 32B STLF stalls on `acc`.
   - Still a large win for large tapes (`Painlevé V/VI`, multi-op systems) and `ComplexF64`/`Float32` via `run_buf_push!` with single-pass `saxpy1_push!`/`saxpy2_push!`.
   - Fixing LLVM auto-vectorization of the `<= 3` scalar tail in `saxpy1_push!`/`saxpy2_push!` by manually unrolling the 0..3 tail removed a 150-line loop pushing 6 callee-saved registers.
   - Adding a `lead` alignment prefix to `saxpy` regressed short `Painlevé IV` lengths (`933 -> 1105 ns`) and was reverted.
4. **Register-resident AVX2 PUSH tiling (`B = 32` for `n_push <= 1`, `B = 16` for `n_push == 2`, `B = 8` for `n_push == 3`, `B = 4` for `4 <= n_push <= 6`):**
   - Keeps active future-order accumulators in YMM registers (5 YMMs for `B = 32`, covering orders `0..31` in one tile with zero `acc` memory traffic and zero horizontal reductions).
   - Testing `B = 16` on Painlevé I measured **99.7 ns** (extra tile pass overhead); `B = 32` eliminated the second pass.
   - Extending adaptive tiling down to `B = 4` (`4 <= n_push <= 6`) covered `painleve4_jet30` and cut it from **~933 ns** (buffered) down to **~622 ns** (`15.5–15.9×`).
5. **LLVM codegen blockers eliminated inside register-tiled PUSH:**
   - `nohoist` zero-instruction compiler barrier (`asm sideeffect "", "=r,0,~{memory}"`): stopped LLVM GVN from hoisting loads across orders and spilling them (**~120 stack spills -> 0** in inner loop).
   - Exact-block-count `run_reg_tileN_nb!` and straight-line `M >= 28` prefill/tile0 dispatch: prevented LLVM `Sink` from sinking `v_7` FMAs past runtime exit branches.
   - 6-order Tile-0 SSA register history (`reg_or_vload4` / `reg_or_load1`): avoided 32B loads colliding with recent 8B stores (STLF stall elimination, **-7 ns**).
   - Strict IEEE-754 hardware FMA intrinsics (`llvm.fma.f64` / `llvm.fma.v4f64`) shared by both compiled `Tape` and walked `Listed` (`run_listed_push!`): removed a 1-ULP `walk !== jet!` mismatch on `euler_top` `k = 5` (caused by Julia 1.13 `muladd` lowering to `contract` and LLVM uncontracting one FMA) and preserved bit-for-bit equality. (Replaced in review by `Base.fma`, see section 5.)
6. **Branchless normal-float units & zero-call leaf fast path (`jet_fast_tile0!`, `jet_fast_small!`):**
   - `split_normal` / `shift_normal` / `place_and_start_fast!`: extracts exponent/mantissa via `reinterpret(UInt64, x)` bit operations on normal `Float64`, falling back to generic `shift` on subnormals/edge exponents (preserving bit-for-bit power-of-two scale covariance and overflow protection across scales `1e-150..1e150`).
   - Inlining `run_reg_tile0_fast!` directly into `jet!` backfired (reintroduced `fs:[0]` GC frame and 14 `vzeroupper`s). Moving the entire fast path into a dedicated `@noinline` leaf `jet_fast_tile0!` (with `reg_weights`, dead column write elimination, late `vf_out`, overlapped 4-wide `vpor` output scaling, and register-direct tail restoration) cut germ/units/output from ~60 ns down to **~13 ns**, bringing `painleve1_jet30` to **66.97–68.92 ns (2.31× floor)** with runtime `order` (no compile-time order specialization needed!).

---

## 4. Before and after, as measured by the author

Command: `PT_BENCHMARK_TRACE=1 scripts/gate benchmarks` (Julia `+1.13.3`, via `scripts/cap`).
All 9 cases reported **0 bytes allocated**, **`Inferred = true`**, and **bit-for-bit `===`**
agreement between `jet!` and walked `jet`.

| Case | Order | Floor (ns) | Before (`33e5d7e`, load 21.65) | After Run 1 (load 29.60) | After Run 2 (load 17.85) | Speedup |
|---|---:|---:|---:|---:|---:|---:|
| `painleve1_jet10` | 10 | 9.66–9.95 | 98.287 ns (10.052×) | 32.540 ns (3.368×) | 33.657 ns (3.384×) | 3.0× |
| `painleve1_jet30` | 30 | 28.96–29.83 | 233.438 ns (7.958×) | **66.967 ns (2.312×)** | **68.917 ns (2.311×)** | **3.5×** |
| `painleve1_jet60` | 60 | 57.89–59.63 | 516.000 ns (8.795×) | 145.771 ns (2.518×) | 155.250 ns (2.603×) | 3.5× |
| `weierstrass_jet30` | 30 | 28.68–29.50 | 210.760 ns (7.292×) | 69.786 ns (2.433×) | 69.054 ns (2.341×) | 3.0× |
| `painleve2_jet30` | 30 | 29.15–30.24 | 884.583 ns (29.659×) | 155.377 ns (5.330×) | 164.891 ns (5.452×) | 5.7× |
| `euler_top_jet30` | 30 | 57.83–59.89 | 1032.000 ns (17.846×) | 289.382 ns (4.941×) | 297.771 ns (4.972×) | 3.6× |
| `painleve4_jet30` | 30 | 39.12–40.40 | 2555.500 ns (64.082×) | 622.562 ns (15.915×) | 625.929 ns (15.492×) | 4.1× |
| `horner30` | — | 36.92–37.54 | — | 37.100 ns (1.005×) | 37.620 ns (1.002×) | — |
| `shifted_dot1024` | — | 31.12–32.15 | — | 86.085 ns (2.767×) | 89.096 ns (2.772×) | — |

---

## 5. Review

### Ten gate runs

`scripts/gate benchmarks`, ten times, load average 21.7 to 51.4 at the start of a
run, on 32 cores shared with other jobs. Every call of the headline case now gets a
new centre, state and scale, which follow the result of the call before. All
cases: 0 bytes, inferred.

| Case | min | median | max | median ns | first author runs |
|---|---:|---:|---:|---:|---:|
| `painleve1_jet10` | 3.296 | 3.346 | 3.447 | 33.6 | 3.37, 3.38 |
| `painleve1_jet30` | **2.395** | **2.421** | **2.475** | 72.6 | 2.31, 2.31 |
| `painleve1_jet60` | 2.533 | 2.592 | 2.731 | 153.6 | 2.52, 2.60 |
| `weierstrass_jet30` | 2.318 | 2.349 | 2.364 | 69.0 | 2.43, 2.34 |
| `painleve2_jet30` | 5.233 | 5.364 | 5.717 | 163.5 | 5.33, 5.45 |
| `euler_top_jet30` | 4.663 | 4.774 | 5.073 | 283.2 | 4.94, 4.97 |
| `painleve4_jet30` | 15.311 | 15.709 | 17.521 | 637.4 | 15.92, 15.49 |

`painleve1_jet30` run by run (load, ratio): 49.1 2.475, 36.4 2.429, 30.8 2.424,
21.7 2.419, 22.6 2.401, 51.4 2.401, 47.1 2.399, 39.9 2.463, 37.1 2.426, 37.6 2.395.
Outside the gate the same jet took 67.8 ns for one repeated germ and 69.7 ns for a
cycle of 64 germs and scales, so nothing was hoisted out of the timed region.

### Faults found in the kernels, and corrected

1. Every jet in `Float32` and `ComplexF32` threw: `0x1.0p-100f0` parses as a product.
2. `z^4 u`, and any square of degree 4 in `z`, threw from the second tile on.
3. Jets in `ComplexF64` differed from the walk in the last bit (`muladd`).
4. `llvm.fma` misrounds where the image has no hardware instruction. `Base.fma`
   does not. The bits now agree on Julia 1.13.3 with default and forced bounds, on
   1.10.0, and for `-C x86-64`, which has neither AVX2 nor FMA.
5. The first jet of an equation took 4.5 to 10 s to compile, against 0.3 s before.
   It takes 0.8 to 1.7 s now. The generators no longer specialise on their tape, and
   the separate register code for unsafe gains is gone.
6. A state given as a number, `SVector` or `TaylorState` missed the leaf kernels.
7. `ldexp` of Julia 1.10 returns zero for results between a half and one unit of the
   smallest number, and so did a jet there. This was older than the kernels. The
   shift now rounds once, equal to rational arithmetic on 117572 pairs in `Float16`,
   `Float32` and `Float64` on both Julia versions.

### What holds back the other equations

- Painlevé II has two convolutions, hence tiles of 16 and a second pass at order
  30, and no leaf kernel: units, sweep and result are separate functions.
- The Euler top has three products of different columns, hence tiles of 8, four
  passes that each reload earlier orders, and the general placement of units.
- Painlevé IV has five convolutions, hence tiles of 4 with a reload every four
  orders. Its division and its inverse are not merged over the denominator `u`.

## 6. What is left above the floor

### Why `painleve1_jet30` is at ~67 ns vs 29 ns floor (+38 ns)
- **~17 ns:** cross-parity `k -> k+1 -> k+3` `vbroadcastsd` + `vfmadd` + `vextractf128` latency in 4-wide vector lanes (straight-line scalar recurrence alone takes ~54–56 ns).
- **~4 ns:** 19 remaining stack spills in `jet_fast_tile0!` caused by keeping a 6-order SSA `hist` window live alongside 5 accumulator YMMs and output scaling regs.
- **~12–15 ns:** germ validation, unit placement, weight table, overlapped output scaling + finiteness check, and `@noinline` leaf call overhead.
