# SVD-Compressed FIR Filter: FPGA Core Datasheet

| | |
|---|---|
| **Core** | `svd_filter`: rank-B SVD-factored FIR filter (B = 2 branches) |
| **Baseline** | `fir_filter`: direct-form FIR with one shared MAC (for comparison) |
| **Language** | SystemVerilog (IEEE 1800-2012) |
| **Target part** | `xc7z007sclg225-2` (Zynq-7000), set in `scripts/synth.tcl` |
| **Tools** | Icarus Verilog 12.0 (simulation), Vivado 2025.2 (synthesis) |
| **Datasheet revision** | 6, 2026-12-08: commit `a5bc8ff` plus uncommitted changes: L∞ output scaling with rounding and saturation (§5), compare-and-wrap buffer pointer, synthesized (§7.1) |

> **Maintenance rule.** Update this file whenever something in `rtl/`, `verif/`,
> `scripts/` or `constraints/` changes. Add a line to the [Revision history](#11-revision-history).
> Every number below gives its source: **[measured]** means a simulation or
> synthesis run, with the date. **[derived]** means it was worked out from the
> RTL and not measured.

---

## 1. Function

The core implements an FIR filter of length N = R·C. The R×C coefficient matrix
**W** is replaced by its rank-B SVD approximation, W ≈ Σ_b (U_b σ_b) V_bᵀ:

```
            ┌────────── branch b (b = 0 … B-1) ─────────────┐
x[n] ──► x_buf (R·C) ──► Vᵀ_b · [x[n], x[n-R], …, x[n-(C-1)R]] ──► u_buf_b (R) ──► (Uσ)_b · [v_b[n], …, v_b[n-R+1]] ──► y_b[n]
                                                                                                                     │
                                                                                y[n] = sat_W(y_0[n] + y_1[n])  ◄──────┘
```

In short:

1. **Vᵀ stage (decimated projection).** C input samples spaced R apart are
   multiplied by row b of Vᵀ (C taps), giving one value v_b[n] per input sample.
2. **Uσ stage (short FIR).** v_b[n] is filtered by an R-tap FIR whose taps are
   column b of U·Σ.
3. **Sum.** The branch outputs (W+1 bits each) are added exactly and
   saturated to W bits.

The golden reference is `FIRSVDFilterPy.filterstep` in `python/aux_functions.py`
(it uses `inputbuffer[::R]` for stage 1 and a per-branch FIR for stage 2). The
matrix layout is `format_W` (column-major reshape, `W[i,j] = h[i + j·R]`).

**Default (synthesized) configuration:** C = 64, R = 101 (6400 taps + 64 zero
pad = 6464), B = 2, so it stores 2·(64 + 101) = 330 coefficients instead of 6464
(**19.6× fewer coefficients**) **[derived]**.

**Application context:** secondary-path model of a cantilever beam for active
vibration control, beam simulated at fs = 416 Hz with `firmem = 6400`
(`python/svd_fir_fpga_validation.py`, "SIMULATION PARAMETERS" cell). The
test-vector generator writes the stimuli with `fs = 400`.

---

## 2. Parameters

### 2.1 `svd_filter` (top)

| Parameter | Default in RTL | `synth.tcl` | `svd_filter_tb` | Meaning |
|---|---|---|---|---|
| `WIDTH` | 16 | **16** | **8** | Width of the input sample, the coefficients and the output |
| `B` | 2 | 2 | 2 | Number of branches. **Used only for the address width; two branches are instantiated by hand** (see §9) |
| `C` | 81 | 64 | 64 | Columns of W = taps per branch in the Vᵀ stage = stride count |
| `R` | 80 | 101 | 101 | Rows of W = taps per branch in the Uσ stage = stride of the Vᵀ stage |
| `OUT_SHIFT_VT` | 0 | 1 † | `` `SVD_OUT_SHIFT_VT`` = 1 | Output shift of the Vᵀ stage (§5) |
| `OUT_SHIFT_US` | 0 | 34 † | `` `SVD_OUT_SHIFT_US`` = 18 | Output shift of the Uσ stage (§5) |

The TB values come from `weights/svd_scaling.svh`, which is generated together
with the weights. † `synth.tcl` uses WIDTH = 16, but the weights are 8-bit, so its
shifts are an approximation: the 8-bit weights × 2⁸ (comment in `synth.tcl`). The
shift only changes which accumulator bits are wired out.

Constraint **[derived]**: `$clog2(R) ≥ $clog2(C)`. The weight-address index field
is `$clog2(R)` bits wide and is also used to address Vᵀ (`svd_filter.sv:16`,
`branch.sv:16,42`).

### 2.2 Internal multiplier instances (per branch, `branch.sv`)

| Instance | N (taps) | X_WIDTH | W_WIDTH | Accumulator (full precision) | Y_WIDTH | OUT_SHIFT |
|---|---|---|---|---|---|---|
| `VTx` | C | W | W | 2W + ⌈log2 C⌉ | V_WIDTH = 2W | `OUT_SHIFT_VT` |
| `US_VTX` | R | 2W | W | 3W + ⌈log2 R⌉ | W + 1 | `OUT_SHIFT_US` |
| `fir_filter.FIR_mult` | R·C | W | W | 2W + ⌈log2 RC⌉ | W | `OUT_SHIFT` (`` `FIR_OUT_SHIFT`` = 20) |

Each `multiplier` outputs `Y = sat(round(acc / 2^OUT_SHIFT))` and a `sat` flag
(`multiplier.sv`, the "Output" block). The `GUARD` parameter was removed in rev 3.

---

## 3. Interface (`svd_filter`)

| Port | Dir | Width | Description |
|---|---|---|---|
| `clk` | in | 1 | System clock. Constrained to 8 ns (125 MHz) in the XDC |
| `reset` | in | 1 | **Active-low**, asynchronous assert |
| `x_clk` | in | 1 | Sample strobe, asynchronous to `clk`. Each **rising edge** writes one sample. It goes through 2 flip-flops for synchronization plus 1 for edge detection |
| `x` | in | WIDTH | Input sample, two's complement. Registered every `clk`; must be stable from the `x_clk` rising edge until at least 4 `clk` cycles later **[derived]** |
| `y` | out | WIDTH | Filter output, two's complement, held until the next result. Scale: y ≈ (exact integer filter output) / 2^(OUT_SHIFT_VT + OUT_SHIFT_US) |
| `y_done` | out | 1 | One-cycle pulse when `y` is updated |
| `y_sat` | out | 1 | **New in rev 3.** 1 if any stage saturated while computing this `y`: the Vᵀ stage of this sample, the Uσ stage of either branch, or the final sum. Registered with `y_done` |
| `load_weight` | in | 1 | Coefficient write enable (one coefficient per `clk`) |
| `weight` | in | WIDTH | Coefficient value |
| `load_weight_addr` | in | `$clog2(B)+1+$clog2(R)` | `{branch, sel, index}`, see §4 |

---

## 4. Coefficient memory map

`load_weight_addr = {branch[$clog2(B)], sel[1], index[$clog2(R)]}`. For
C = 64, R = 101 this is 9 bits:

| `branch` | `sel` | Target | Index range | File (`weights/`) |
|---|---|---|---|---|
| 0 | 0 | Branch 0 Vᵀ (`b_0.VTx`) | 0 … C-1 | `B0VT_weights.hex` |
| 0 | 1 | Branch 0 Uσ (`b_0.US_VTX`) | 0 … R-1 | `B0US_weights.hex` |
| 1 | 0 | Branch 1 Vᵀ (`b_1.VTx`) | 0 … C-1 | `B1VT_weights.hex` |
| 1 | 1 | Branch 1 Uσ (`b_1.US_VTX`) | 0 … R-1 | `B1US_weights.hex` |

- Writes take one cycle (`ram.sv`). While `load_weight = 1` the multiplier's
  RAM address is taken from `load_weight_addr` instead of the tap counter
  (`multiplier.sv:156`), so **do not load coefficients while samples are being
  processed**.
- Coefficient RAMs are **not cleared by reset**. Load them after every
  power-up.
- Tap order: index *i* multiplies the *i*-th sample read, newest first
  (x[n − i·R] for Vᵀ, v[n − i] for Uσ).
- The weight files are generated by `python/svd_fir_fpga_validation.py`
  ("HARDWARE EXPORT" cells). `quantize_matrix` uses separate full-scale
  factors for Vᵀ and Uσ, so the hardware gain differs from the float model by a
  constant. The Python comparison normalizes both before comparing.
- **Whenever the weights change, re-run the "FIXED-POINT SCALING (L-INFINITY)"
  cell** to regenerate `weights/svd_scaling.svh` (and `fir_scaling.svh`).
  Stale shifts mean either lost precision or saturation (`y_sat`).

---

## 5. Number format and scaling (rev 3)

Integer two's complement, with no fixed binary point in the RTL. Coefficients are
quantized by `quantize_matrix` (`scale = (2^(w−1) − 1) / max|·|`). Each
multiplier stage then works as follows:

1. **Accumulates at full precision.** The accumulator is X_WIDTH + W_WIDTH +
   ⌈log2 N⌉ bits wide, so it cannot overflow for any input **[derived]**.
2. **Rounds half up at no cost.** The accumulator starts at 2^(OUT_SHIFT−1)
   instead of 0.
3. **Shifts and saturates the output.** `Y = acc >>> OUT_SHIFT`, clipped to
   ±(2^(Y_WIDTH−1)) and with `sat = 1` when clipped. Precision is lost only at
   this one point per stage.

| Signal | Width | Formula (W = 8 values) |
|---|---|---|
| x, Vᵀ coeff, Uσ coeff | W | given |
| v_b (Vᵀ out) | 2W | sat₂W(round(Σ x·vᵀ / 2^1)) |
| y_b (Uσ out) | W+1 | sat_W+1(round(Σ v·uσ / 2^18)) |
| y | W | sat_W(y_0 + y_1) (exact sum in W+2 bits) |

**How OUT_SHIFT is chosen (L∞ scaling).** This is done in
`python/aux_functions.py:linf_svd_shifts` / `linf_fir_shift`. For a sinusoidal input
of amplitude x_max = 2^(W−1), the output amplitude is |H(e^jω)|·x_max. Each shift
is the smallest one that keeps max_ω |H|·x_max inside the stage's output word:

- **Vᵀ stage:** H = V_b(z^R) (taps spaced R). The bound must fit 2W bits.
- **Uσ stage:** a sinusoid passes through both stages at the same frequency, so
  the bound is the cascade |V_b(ω)·U_b(ω)| / 2^OUT_SHIFT_VT. Each branch must fit
  W+1 bits and the branch sum Σ_b must fit W bits.
- **FIR:** H = full FIR, which must fit W bits.

Inputs that are not sinusoidal (impulses, chirps) can exceed the L∞ bound, up to
the L1 bound Σ|h|. The stage then saturates and raises `y_sat` instead of wrapping.
For the current 8-bit weights the L∞ bound is 0–1 bit below L1 per stage, because
the secondary path is resonant (analysis of 2026-12-08). The shifts match the bit
positions of the old hand-tuned `GUARD`. The gain comes from rounding instead of
truncating, from dropping the old `/2` of the sum, and from saturating instead of
wrapping.

**Measured datapath SNR** **[measured 2026-12-08]**: the RTL output against
infinite-precision arithmetic with the same quantized weights
(`datapath_snr_db`). The RTL output equals `svd_fixed_point_model` /
`fir_fixed_point_model` bit for bit on every sample, `sat` flags included.

| Stimulus (1000 samples) | Rev 3 (L∞, round, sat) | Rev 1/2 (GUARD, truncation) | Gain | Saturations |
|---|---|---|---|---|
| `impulse` | 8.0 dB | −12.0 dB | +20.0 dB | 0 |
| `harmonic` | 43.4 dB | 31.0 dB | +12.3 dB | 0 |
| `chirp` | 27.6 dB | 15.5 dB | +12.1 dB | 0 |
| `harmonic_dec` | 38.7 dB | 26.3 dB | +12.4 dB | 0 |
| FIR, `samples.hex` (W = 16, full-scale input) | 86.2 dB | not comparable (§9 5b) | — | 0 |

The SVD figures are for the 8-bit output word. The impulse response is small
compared with full scale, so it uses only a few LSBs, which explains its low SNR.
The rev 1/2 column uses the old RTL, and its output was also checked bit-exact
against a model of the old arithmetic.

---

## 6. Timing and operation

### 6.1 Reset and start-up

After `reset` is released, each `circ_buf` spends **DEPTH cycles writing zeros**
(RESET state of `circ_buf.sv`) and ignores writes until it finishes:

| Buffer | DEPTH | Clear time @125 MHz |
|---|---|---|
| `x_buf` | R·C = 6464 | 51.7 µs |
| `u_buf` (per branch) | R = 101 | 0.8 µs |

Startup sequence (as in `svd_filter_tb`): release reset, wait ≥ R·C cycles, load
2·(C+R) coefficients, then start `x_clk`.

### 6.2 Per-sample sequence

Each step starts the next one with a one-cycle pulse:

1. `x_clk`↑ → synchronizer → `x_wr_en` pulse → `x_buf` writes the sample, and
   `x_sparser` and both `VTx` start together.
2. `x_sparser` produces C read addresses (newest first, stride R, modulo R·C),
   one every 2 cycles. `VTx` does one MAC every 2 cycles (LOAD_ACC / MULTIPLY).
3. `VTx.calc_done` → `u_buf` writes v_b[n], and `u_sparser` (stride 1) and
   `US_VTX` start.
4. `US_VTX.calc_done` from both branches → registered sum → `y_done`.

Multiplier FSM: `RESET → IDLE → START → WAIT_CYCLES(3) → {LOAD_ACC, MULTIPLY}×N → DONE`.
Sparser FSM: `RESET → IDLE → START → WAIT_WRITE → {CALCULATE_ADDRESS, READ}×N → DONE`.
(State encodings: `scripts/multiplier_states.txt`, `scripts/sparser_states.txt`.)

### 6.3 Latency and throughput

| Quantity | Value | Source |
|---|---|---|
| Latency `x_clk`↑ → `y_done` | **345 clk** (C = 64, R = 101), the same for all 1000 samples | **[measured]** 2026-12-08, `svd_filter_tb`, `HARMONIC_DEC`, WIDTH = 8. Since rev 3 the TB samples `y` one edge after `y_done`, so `cycle_cnt` logs 346. The RTL latency is unchanged (rev 3 adds no pipeline stage) |
| Latency formula | ≈ 2·(C + R) + 15 clk | **[derived]** each MAC loop is 2N + 5 cycles, the rest is sync and output overhead |
| Latency @125 MHz | 2.76 µs | 345 × 8 ns |
| MACs per output | B·(C + R) = 330 on 2·B = 4 multipliers, vs 6400 on 1 multiplier for `fir_filter` | **[derived]** |
| `fir_filter` latency (6400 taps, 1 MAC) | **12 808 clk** (= 2·6400 + 8), the same for all 1000 samples | **[measured]** 2026-12-08, `fir_filter_tb` |
| SVD vs FIR cycles per output | 12 808 / 345 ≈ **37×** fewer cycles | **[measured]** |
| Max sample rate (safe) | f_clk / 345 ≈ **362 kHz** @125 MHz (≈ 432 kHz at the W = 16 Fmax of 149 MHz) | **[derived]**, one sample in flight. A new `start` that arrives while a multiplier is busy is **dropped silently** (FSM not in IDLE) |
| Margin at fs = 416 Hz | ≈ 300 000 clk per sample, about 870× headroom | **[derived]** |

The x_clk rate in the testbench is a 10 µs period (100 kHz), not the 400 Hz the TB
comment says. It is well below the maximum rate.

---

## 7. Resource utilization and timing (synthesis only)

Flow: `make synth` (from `work/`), which runs `scripts/synth.tcl`:
`synth_design -flatten_hierarchy none` with the generics above, followed by
`report_timing_summary` and `report_utilization`. **There is no implementation
(place and route) or bitstream step.** The numbers are post-synthesis estimates.

### 7.1 Current RTL (rev 5: L∞-calibrated shifts + compare-and-wrap pointer) **[measured 2026-12-08]**

Both runs use `synth.tcl` with B = 2, C = 64, R = 101 and DSP inference on:

- **WIDTH = 16:** `make synth`, output in `work/output/`. OUT_SHIFT_VT = 1,
  OUT_SHIFT_US = 34, the approximate WIDTH = 16 values in `synth.tcl`.
- **WIDTH = 8:** a scratch copy of `synth.tcl` with WIDTH = 8 and the exact
  calibrated shifts from `svd_scaling.svh` (1 / 18). This is the configuration
  verified in simulation.

Device totals are for `xc7z007s`.

| Resource | W = 16 rev 1 | W = 16 rev 3 | **W = 16 rev 5** | W = 8 rev 1 | W = 8 rev 3 | **W = 8 rev 5** | Available |
|---|---|---|---|---|---|---|---|
| LUT as logic | 1025 | 1192 | **1157** (8.0 %) | 834 | 920 | **885** (6.1 %) | 14 400 |
| LUT as memory | 1840 | 1840 | **1840** (30.7 %) | 920 | 920 | **920** (15.3 %) | 6 000 |
| Registers | 1021 | 1110 | **1110** (3.9 %) | 651 | 694 | **694** (2.4 %) | 28 800 |
| F7 / F8 muxes | 848 / 416 | 848 / 416 | 848 / 416 | 424 / 208 | 424 / 208 | 424 / 208 | 8 800 / 4 400 |
| BRAM tiles | 0 | 0 | 0 | 0 | 0 | 0 | 50 |
| DSP48E1 | 6 | 6 | **6** | 2 | 2 | **2** | 66 |
| WNS @ 8 ns | +0.828 | +0.828 | **+1.269 ns** | +0.828 | +0.828 | **+2.270 ns** | |
| Est. Fmax | ≈ 139 MHz | ≈ 139 MHz | **≈ 149 MHz** | ≈ 139 MHz | ≈ 139 MHz | **≈ 175 MHz** | |

WHS is +0.055 ns in all runs. Rev 1 is the original RTL. Rev 3 adds L∞ scaling,
rounding and saturation. Rev 5 replaces the `circ_buf` modulo with
compare-and-wrap.

- **Rev 5 change:** `circ_buf.sv` now uses
  `wr_ptr <= (wr_ptr == DEPTH-1) ? '0 : wr_ptr + 1'b1` instead of
  `(wr_ptr + 1) % DEPTH`. This removes the 11-level modulo path (9 × CARRY4)
  from `x_buf` and from both `u_buf` (DEPTH = 101). Result: **−35 LUTs** at both
  widths, WNS +0.44 ns at W = 16 and +1.44 ns at W = 8. There are no extra
  registers, and simulation output is byte-identical to rev 3.
- **New critical path, W = 16:** `b_0/US_VTX/x_reg → product_reg`, 3 levels
  (2 cascaded DSP48E1 + LUT2), 6.58 ns. This is the 32 × 16 product split over
  two DSPs. The multiplier is not pipelined (`product <= x_reg * a_reg` in one
  cycle). A DSP pipeline register (MREG) would raise this limit, but needs one
  more wait cycle in the FSM **[derived]**.
- **New critical path, W = 8:** `b_0/VTx/a_reg → product_reg`, 7 levels
  (CARRY4 × 3 + LUTs), 5.58 ns. Vivado built this 8 × 8 multiplier in LUTs (only 2
  DSPs are used at W = 8).
- **Slack of the rev-3 paths at W = 16** (`get_timing_paths` on the rev-3
  `post_synth.dcp`):

  | Path | Slack | Logic levels |
  |---|---|---|
  | `US_VTX.y_reg` → saturation → `y_sat_reg` | +2.88 ns | 8 |
  | `US_VTX.accumulator` (52 bits) | +4.26 ns | 15 |
  | `VTx.y_reg` → saturation → `u_buf.ram_din` | +5.48 ns | 3 |

- With WIDTH = 16 the `US_VTX` product is 32 × 16 bits, which needs 2 DSP48E1
  (25 × 18), so 6 DSPs in total **[derived]** from the DSP count.
- Warnings:
  - 8-7129: `branch.x_clk` has no load.
  - 8-681: the 1 ms `x_clk` period in the XDC is out of range and is cropped to
    214 µs. This is harmless, because `x_clk` is in an asynchronous clock group.
  - There are no critical warnings or errors.
- The LUTRAM is dominated by `x_buf` (R·C·W = 6464 × W bits). Padding R·C to a
  power of two (8192) was considered and rejected: it would add about 27 % LUTRAM
  for the same timing gain (decision of 2026-12-08).
- These reports are not in `synth_results/`. Copy `work/output/` there by hand
  if you want to keep them.

### 7.2 Archived runs in `synth_results/` (older RTL, **stale**)

These were produced between 2026-05-26 and 2026-06-14, **before** commit
`e3c4ed1` (2026-07-22) split the multiplier widths (the Vᵀ output became 2W).
They were synthesized with the old single-`WIDTH` multiplier, WIDTH = 16. Use
them only for the history of design choices.

| Run | LUT logic | LUT mem | FF | BRAM | DSP | WNS @8 ns |
|---|---|---|---|---|---|---|
| `svd_output_both_rams_with_dsp` | 764 | 1776 | 764 | 0 | 4 | +0.828 ns |
| `svd_output_both_rams_no_dsp` | 1712 | 1776 | 764 | 0 | 0 | +0.657 ns |
| `fir_output_both_rams_with_dsp` (C = R = 80, 6400 taps) | 493 | 3200 | 258 | 0 | 1 | +1.179 ns |
| `fir_output_both_rams_no_dsp` | 734 | 3200 | 258 | 0 | 0 | +0.657 ns |
| `svd_output_ram` (BRAM variant) | 534 | 0 | 657 | 7 | 4 | — |
| `svd_output_hard_coded` (ROM coefficients) | 584 | 0 | 619 | 5 | 4 | — |

The memories use `(* ram_style = "distributed" *)` (`ram.sv:12`), so they map to
LUTRAM, not BRAM.

---

## 8. Verification

Run from `SVD_FPGA/work/` (where `Makefile` is a symlink to `scripts/Makefile`):

| Command | Action |
|---|---|
| `make help` | Lists targets and testbenches (one per `scripts/*_filelist.f`) |
| `make simulation TB=<name>` | `iverilog -g2012 -c scripts/<name>_filelist.f`, then `vvp` |
| `make wave TB=<name>` | VCD → `sim/waves.fst`, opens GTKWave |
| `make synth` | Vivado batch synthesis → `work/output/` (copy it to `synth_results/<run>/` by hand) |
| `make clean` | Deletes `output/`, `*.out *.vcd *.fst *.txt *.jou *.log`. **This also deletes `SVD_results_*.txt`, which the Python validation reads** |

| Testbench | DUT | Status on 2026-12-08 | What it checks |
|---|---|---|---|
| `svd_filter_tb` | `svd_filter` (W = 8, C = 64, R = 101, shifts from `svd_scaling.svh`) | **Runs**, 1000/1000 outputs on all 4 stimuli (rev 3) | Output is 0 after reset (self-check). Then streams one of `python/{impulse,harmonic,chirp,harmonic_dec}.hex` (selected with `file_sel`, default `HARMONIC_DEC`) and logs `idx, x, y, cycle_cnt, sat` to `SVD_results_<stim>.txt`. **Checked offline**: bit-exact against `svd_fixed_point_model` (1000/1000 on all 4 stimuli), plus SNR (§5) in the last cell of `svd_fir_fpga_validation.py` |
| `fir_filter_tb` | `fir_filter` (W = 16, C = R = 80, shift from `fir_scaling.svh`) | **Runs**, 1000 outputs, 12 808 clk each (rev 3) | Output is 0 after reset (self-check). Streams `python/samples.hex` with each 8-bit sample in the top byte (full scale, rev 3) and logs `idx, x, y, cycle_cnt, sat` to `FIR_results.txt`. Bit-exact against `fir_fixed_point_model` on 999/999 samples. The first logged line (`idx = -1`, `x`) comes from a computation started while the weights were still loading (the TB enables `x_clk` before `load_weights`), so ignore it |
| `multiplier_tb` | 2 DUTs: N = 4, 8 × 8. `dut`: OUT_SHIFT = 0, full 18-bit Y. `dut_s`: OUT_SHIFT = 4, 8-bit Y | **Runs, self-checking: 28 PASS / 0 FAIL** (rev 3) | Coefficients are loaded through `load_weight` and X is held constant. `dut` is compared with the exact Σ A·X. `dut_s` is compared with sat(⌊(Σ + 8)/16⌋), `sat` flag included. Cases: all-ones, single tap, signed, zero, back-to-back, max positive, negative X, rounding ties (±0.5, ±1.5), negative saturation, most negative product |
| `circ_buf_tb` | `circ_buf` (DEPTH = 10) | **Runs, self-checking: PASS, 0 errors** (rev 6) on the rev-5 and the original `circ_buf` | Waits out the DEPTH-cycle RESET clear. Then, against a shadow memory: non-zero pre-fill, clear, sequential write of 10, burst of 5 (crosses the DEPTH−1 → 0 wrap). Checks the read-back of all addresses after each phase, and `o_wr_ptr` = writes mod DEPTH after every write. Fault-injection check: a wrap one address early → FAIL (49 errors); the old 2-cycle reset wait → FAIL (65 errors) |
| `counter_tb` | `counter` | Compiles | Toolchain smoke test |

The SVD stimulus files are 8-bit (`write_hex`) and so are the coefficients
(`weights_to_hex(..., width=8)`). `$readmemh` zero-extends them at WIDTH = 16, so
**the verified SVD configuration is WIDTH = 8 only**.

Since rev 3, both filter TBs log on `@(posedge clk) if (y_done)`. They used to log
on `@(posedge y_done)`, which raced with the `y` update made by the same edge. In
the FIR TB the race resolved the wrong way and the log was one sample late.

---

## 9. Known issues and limitations

| # | Severity | Issue | Location |
|---|---|---|---|
| ~~1~~ | **Fixed (rev 2)** | The output adder was hard-coded to 9 bits (`y = y_sum[8:1]`), so for WIDTH ≠ 8 the output was truncated and its sign lost. It is now `logic signed [WIDTH:0] y_sum; y = y_sum[WIDTH:1]`, and WIDTH = 8 output is bit-identical to before. WIDTH = 16 is still **not simulated**, because the stimulus and weight files are 8-bit (§8). | `svd_filter.sv:116–134` |
| 2 | Medium | `B` is not used structurally: exactly two `branch` instances are hand-written and the sum is `y_0 + y_1`. Changing `B` only changes the address width. | `svd_filter.sv:70–114` |
| ~~3~~ | **Fixed (rev 3)** | Accumulators had too few guard bits and no saturation. They are now full precision, with L∞ output shift, rounding and saturation plus a `y_sat` flag (§5). | `multiplier.sv` |
| 3b | Low | The shifts are compile-time parameters, but the weights can be reloaded at run time through `load_weight`. Loading a different weight set without rebuilding with its `.svh` gives the wrong scaling. | `svd_filter.sv` parameters |
| 4 | Medium | A sample that arrives while a multiplier FSM is busy is dropped with no error flag. | `multiplier.sv:64–67` |
| ~~5~~ | **Fixed (rev 2, scaling rev 3)** | `fir_filter` passed the old `.WIDTH` to `multiplier`. It now passes `X_WIDTH = W_WIDTH = Y_WIDTH = WIDTH` and `OUT_SHIFT` (L∞, 20 for the current weights). `FIR_results.txt` values are not comparable with runs from before rev 3. | `fir_filter.sv` |
| ~~5b~~ | **Fixed (rev 3)** | `fir_filter_tb` zero-extended the 8-bit `samples.hex`, so negative samples became 128…255. It now sends `{sample, 8'h00}`: correctly signed and full scale. | `verif/fir_filter_tb.sv` |
| 5c | Low | `fir_filter_tb` enables `x_clk` before loading the weights, so the first output is computed from partly loaded weights (the `idx = -1` line). | `verif/fir_filter_tb.sv` |
| ~~6~~ | **Fixed (rev 2)** | `multiplier_tb` was rewritten for the current ports and made self-checking. `ram.sv` was added to `multiplier_filelist.f`. | `verif/multiplier_tb.sv` |
| 7 | Low | `multiplier` end-of-loop test `tap_index == $clog2(N)'(N)` truncates N. For N a power of two (C = 64) it compares with 0 and only works because the counter wraps. | `multiplier.sv:79` |
| 8 | Low | The XDC is the Zybo Z7 master file (xc7z010/020, clg400) but the part is `xc7z007sclg225-2`. Only the clocks are active (no pin LOCs), which is fine for synthesis-only use but not enough for implementation. | `constraints/`, `synth.tcl` |
| ~~8b~~ | **Fixed (rev 5)** | The critical path was the non-power-of-two modulo `(wr_ptr + 1) % DEPTH`. It is now compare-and-wrap (§7.1). | `circ_buf.sv:114` |
| 8c | Low | The multiplier is not pipelined, so the product is the critical path in both widths (§7.1). | `multiplier.sv`, MULTIPLY state |
| 9 | Info | `branch.x_clk` is an unused port (Vivado warning 8-7129). `rom.sv` and `counter.sv` are not used by `svd_filter`, but `synth.tcl` reads all of `rtl/*.sv` anyway. | |
| ~~11~~ | **Fixed (rev 6)** | `circ_buf_tb` started writing during the `circ_buf` RESET clear, so the first 4 writes were lost and 2 of 3 checks failed. It now waits DEPTH + 2 cycles, checks the write pointer, pre-fills with non-zero data and prints a PASS/FAIL total. | `verif/circ_buf_tb.sv` |
| 10 | Info | Makefile: `SCRIPT_DIR` and `FST` are defined twice, and `TCL_SCRIPT` (`gtkwave_setup.tcl`) and `SOURCES` are unused. `VIVADO_SRC` is commented out, so `vivado` must already be on PATH. | `scripts/Makefile` |

---

## 10. File map

| Path | Content |
|---|---|
| `rtl/svd_filter.sv` | Top: input buffer, sample-strobe sync, x-sparser, 2 branches, output sum |
| `rtl/branch.sv` | One SVD branch: `VTx` multiplier → `u_buf` → `u_sparser` → `US_VTX` multiplier |
| `rtl/multiplier.sv` | Sequential single-MAC dot product (N taps) with its own coefficient RAM |
| `rtl/sparser.sv` | Read-address generator: N addresses, stride DELTA, newest first, with wrap |
| `rtl/circ_buf.sv` | Circular buffer (single-port RAM + RESET/READ/WRITE FSM), clears to 0 on reset |
| `rtl/ram.sv` | Single-port distributed RAM, 1-cycle synchronous read, read-or-write |
| `rtl/fir_filter.sv` | Direct-form FIR baseline (N = R·C taps, one MAC) |
| `rtl/rom.sv`, `rtl/counter.sv` | Unused / smoke test |
| `verif/*_tb.sv` | Testbenches (§8) |
| `scripts/Makefile`, `scripts/*_filelist.f`, `scripts/synth.tcl` | Build flow |
| `constraints/Zybo-Z7-Master.xdc` | Clock constraints (clk 8 ns, x_clk 1 ms, asynchronous groups) |
| `weights/*.hex` | Coefficients (8-bit SVD, 16-bit FIR) |
| `weights/svd_scaling.svh`, `weights/fir_scaling.svh` | Generated `` `define``s with the L∞ output shifts, included by the TBs (rev 3) |
| `python/svd_fir_fpga_validation.py`, `python/aux_functions.py` | Weight and stimulus generation, golden model, FPGA vs Python comparison. Since rev 3 also: L∞ shift generation, bit-exact fixed-point models, datapath SNR |
| `synth_results/<run>/` | Archived Vivado reports (§7.2) |

---

## 11. Revision history

| Rev | Date | RTL commit | Change |
|---|---|---|---|
| 1 | 2026-12-08 | `a5bc8ff` | First version. SVD TB re-run (345 clk latency), synthesis re-run on current RTL, stale reports and broken TBs recorded |
| 2 | 2026-12-08 | `a5bc8ff` + uncommitted | **Output adder:** now WIDTH+1 bits (issue 1). **`fir_filter`:** multiplier parameters fixed (issue 5). **`multiplier_tb`:** rewritten, self-checking, and `ram.sv` added to its filelist (issue 6). Simulated: multiplier 8/8 PASS, SVD (W = 8) output bit-identical to rev 1, FIR 12 808 clk/output matching the NumPy model. Synthesis **not** re-run |
| 3 | 2026-12-08 | `a5bc8ff` + uncommitted | **Fixed-point scaling.** `multiplier`: full-precision accumulator, `OUT_SHIFT` with round-half-up and saturation, new `sat` output; `GUARD` removed. `branch`/`svd_filter`: `OUT_SHIFT_VT/US` parameters, Uσ output W+1 bits, exact branch sum saturated to W (replaces `/2`), new `y_sat` port. `fir_filter`: `OUT_SHIFT`, `y_sat`. **Python:** `linf_svd_shifts`, `linf_fir_shift`, `write_scaling_svh`, bit-exact models, `datapath_snr_db`. **TBs:** include the `.svh` files, log `sat`, sample `y` synchronously (race fix), FIR stimulus at full scale, `multiplier_tb` gets a scaled DUT. Simulated: multiplier 28/28 PASS; SVD bit-exact on 4 stimuli, SNR +12 to +20 dB vs rev 2; FIR bit-exact, 86 dB. Synthesis **not** re-run |
| 4 | 2026-12-08 | `a5bc8ff` + uncommitted (same RTL as rev 3) | Synthesis of the rev-3 RTL: WIDTH = 16 via `make synth` (shifts 1/34) and WIDTH = 8 with the calibrated shifts (1/18). +167 LUT / +89 FF at W = 16, no DSP/LUTRAM change, WNS unchanged at +0.828 ns, new paths ≥ +2.88 ns. §7.1 updated |
| 5 | 2026-12-08 | `a5bc8ff` + uncommitted | **`circ_buf`:** compare-and-wrap write pointer instead of `% DEPTH` (issue 8b). Simulated: SVD and FIR output byte-identical to rev 3. `circ_buf_tb` was run for the first time and found to fail 2/3 checks, identically before and after the change (new issue 11). Synthesized: −35 LUT at W = 16 and W = 8, WNS +1.269 ns (≈ 149 MHz) at W = 16 and +2.270 ns (≈ 175 MHz) at W = 8. Critical path is now the unpipelined multiplier (issue 8c) |
| 6 | 2026-12-08 | `a5bc8ff` + uncommitted (RTL same as rev 5) | **`circ_buf_tb` corrected** (issue 11): waits for the RESET clear, checks `o_wr_ptr` after every write (covers the compare-and-wrap), non-zero pre-fill before the clear test, PASS/FAIL summary. PASS on the rev-5 and the original `circ_buf`, FAIL on both injected faults |
