`timescale 1ns/1ps

// Self-checking testbench for multiplier.sv (sequential single-MAC dot product).
// Coefficients are written into the DUT's internal RAM through the
// load_weight port; X is held constant during a computation, so the
// expected result is sum_i A[i] * X.
// Two DUTs share all inputs:
//   dut  : OUT_SHIFT = 0, Y_WIDTH = full accumulator -> Y must equal the exact dot
//   dut_s: OUT_SHIFT = 4, Y_WIDTH = 8 -> Y must equal sat(floor((dot + 8) / 16)),
//          i.e. round half up then saturate; sat must flag the saturated cases.

module multiplier_tb;

    // ─────────────────────────────────────────────
    // Parameters
    // ─────────────────────────────────────────────
    localparam N          = 4;
    localparam X_WIDTH    = 8;
    localparam W_WIDTH    = 8;
    localparam Y_WIDTH    = X_WIDTH + W_WIDTH + $clog2(N);  // full accumulator
    localparam S_SHIFT    = 4;                               // scaled DUT
    localparam S_WIDTH    = 8;
    localparam CLK_PERIOD = 10;

    // ─────────────────────────────────────────────
    // DUT Signals
    // ─────────────────────────────────────────────
    logic                        clk;
    logic                        rst_n;
    logic                        start;
    logic signed [X_WIDTH-1:0]   X;
    logic signed [Y_WIDTH-1:0]   Y;
    logic                        calc_done;
    logic                        sat;
    logic signed [S_WIDTH-1:0]   Y_s;
    logic                        sat_s, calc_done_s;

    logic                        load_weight;
    logic [$clog2(N)-1:0]        load_weight_addr;
    logic [W_WIDTH-1:0]          weight;

    integer n_pass = 0;
    integer n_fail = 0;

    // ─────────────────────────────────────────────
    // DUT Instantiation
    // ─────────────────────────────────────────────
    multiplier #(
        .N       (N),
        .X_WIDTH (X_WIDTH),
        .W_WIDTH (W_WIDTH),
        .Y_WIDTH (Y_WIDTH),
        .OUT_SHIFT(0)
    ) dut (
        .clk              (clk),
        .rst_n            (rst_n),
        .start            (start),
        .X                (X),
        .Y                (Y),
        .sat              (sat),
        .calc_done        (calc_done),
        .load_weight      (load_weight),
        .load_weight_addr (load_weight_addr),
        .weight           (weight)
    );

    multiplier #(
        .N       (N),
        .X_WIDTH (X_WIDTH),
        .W_WIDTH (W_WIDTH),
        .Y_WIDTH (S_WIDTH),
        .OUT_SHIFT(S_SHIFT)
    ) dut_s (
        .clk              (clk),
        .rst_n            (rst_n),
        .start            (start),
        .X                (X),
        .Y                (Y_s),
        .sat              (sat_s),
        .calc_done        (calc_done_s),
        .load_weight      (load_weight),
        .load_weight_addr (load_weight_addr),
        .weight           (weight)
    );

    // ─────────────────────────────────────────────
    // Clock Generation
    // ─────────────────────────────────────────────
    initial clk = 0;
    always #(CLK_PERIOD/2) clk = ~clk;

    // ─────────────────────────────────────────────
    // Helpers — flat packed vectors for task args
    // iverilog does not support unpacked array ports
    // in tasks/functions, so we pass a flat vector
    // [N*W_WIDTH-1:0] and slice with +: inside.
    //
    // Packing convention (MSB → LSB):
    //   flat[N*W_WIDTH-1 -: W_WIDTH] = A[N-1]
    //   ...
    //   flat[W_WIDTH-1   -: W_WIDTH] = A[0]
    // ─────────────────────────────────────────────

    // Write the coefficients into the DUT RAM, one per clock
    task automatic load_coeffs(input logic [N*W_WIDTH-1:0] flat);
        @(posedge clk); #1;
        load_weight = 1'b1;
        for (int i = 0; i < N; i++) begin
            load_weight_addr = i;
            weight           = flat[i*W_WIDTH +: W_WIDTH];
            @(posedge clk); #1;
        end
        load_weight      = 1'b0;
        load_weight_addr = '0;
        @(posedge clk); #1;
    endtask

    // Software dot product (exact)
    function automatic integer expected_dot(
        input logic [N*W_WIDTH-1:0] flat,
        input logic [X_WIDTH-1:0]   x_val
    );
        integer acc;
        acc = 0;
        for (int i = 0; i < N; i++)
            acc = acc + ($signed(flat[i*W_WIDTH +: W_WIDTH]) * $signed(x_val));
        expected_dot = acc;
    endfunction

    // ─────────────────────────────────────────────
    // Task : apply_reset
    // ─────────────────────────────────────────────
    task automatic apply_reset();
        $display("[%0t] >> RESET asserted", $time);
        rst_n            = 0;
        start            = 0;
        X                = '0;
        load_weight      = 0;
        load_weight_addr = '0;
        weight           = '0;
        repeat(4) @(posedge clk); #1;
        rst_n = 1;
        @(posedge clk); #1;
        $display("[%0t] >> RESET released", $time);
    endtask

    // ─────────────────────────────────────────────
    // Task : run_multiply
    // flat_coeff : N*W_WIDTH packed vector
    //              flat[i*W_WIDTH +: W_WIDTH] = A[i]
    // x_val      : input sample (held for the whole computation)
    // tag        : display label
    // ─────────────────────────────────────────────
    // Expected output of the scaled DUT: round half up, shift (floor), saturate
    function automatic integer rounded_scaled(input integer dot);
        rounded_scaled = (dot + (1 << (S_SHIFT-1))) >>> S_SHIFT;
    endfunction
    function automatic logic expected_sat(input integer dot);
        integer q;
        q = rounded_scaled(dot);
        expected_sat = (q > (1 << (S_WIDTH-1)) - 1) || (q < -(1 << (S_WIDTH-1)));
    endfunction
    function automatic integer expected_scaled(input integer dot);
        integer q;
        q = rounded_scaled(dot);
        if (q >  (1 << (S_WIDTH-1)) - 1) q =  (1 << (S_WIDTH-1)) - 1;
        if (q < -(1 << (S_WIDTH-1)))     q = -(1 << (S_WIDTH-1));
        expected_scaled = q;
    endfunction

    task automatic run_multiply(
        input logic [N*W_WIDTH-1:0] flat_coeff,
        input logic [X_WIDTH-1:0]   x_val,
        input string                tag
    );
        integer exp, exp_s;
        integer got, got_s;
        logic   exp_sat;

        // Load coefficients into the DUT RAM and set the input sample
        load_coeffs(flat_coeff);
        X = x_val;

        // Pulse start for one cycle
        @(posedge clk); #1;
        start = 1;
        @(posedge clk); #1;
        start = 0;

        // Wait for DUT to finish
        @(posedge calc_done); #1;

        exp   = expected_dot(flat_coeff, x_val);
        got   = Y;
        exp_s   = expected_scaled(exp);
        exp_sat = expected_sat(exp);
        got_s = Y_s;

        $display("[%0t] %s", $time, tag);
        $display("         X        = %0d (0x%02h)", $signed(x_val), x_val);
        for (int i = 0; i < N; i++)
            $display("         A[%0d]    = %0d", i, $signed(flat_coeff[i*W_WIDTH +: W_WIDTH]));
        $display("         Y (DUT)  = %0d", got);
        $display("         dot(A,X) = %0d", exp);
        if (got == exp && !sat) begin
            $display("         PASS (exact)");
            n_pass++;
        end else begin
            $display("         FAIL (exact)");
            n_fail++;
        end
        $display("         Y_s (DUT, >>%0d, %0d bit) = %0d sat=%0b | expected %0d sat=%0b",
                 S_SHIFT, S_WIDTH, got_s, sat_s, exp_s, exp_sat);
        if (got_s == exp_s && sat_s == exp_sat) begin
            $display("         PASS (scaled)");
            n_pass++;
        end else begin
            $display("         FAIL (scaled)");
            n_fail++;
        end

        // Let FSM return to IDLE before next test
        @(posedge clk); #1;
    endtask

    // ─────────────────────────────────────────────
    // Waveform dump
    // ─────────────────────────────────────────────
    initial begin
        $dumpfile(`VCD_FILE);
        $dumpvars(0, multiplier_tb);
    end

    // ─────────────────────────────────────────────
    // Timeout watchdog
    // ─────────────────────────────────────────────
    initial begin
        #(CLK_PERIOD * 5000);
        $display("[%0t] WATCHDOG TIMEOUT", $time);
        $finish;
    end

    // ─────────────────────────────────────────────
    // Test Sequence
    //
    // Flat coefficient format for N=4, W_WIDTH=8:
    //   32'hA3_A2_A1_A0  where A[i] = flat[i*8 +: 8]
    //   so A[0]=A0, A[1]=A1, A[2]=A2, A[3]=A3
    // ─────────────────────────────────────────────
    initial begin
        apply_reset();

        // ── Test 1: All-ones ──────────────────────
        // A=[1,1,1,1], X=4 → dot = 16
        $display("\n[TEST 1] All-ones coefficients");
        run_multiply(32'h01_01_01_01, 8'd4, "A=[1,1,1,1] X=4");

        // ── Test 2: Single non-zero coefficient ───
        // A=[1,0,0,0], X=127 → dot = 127
        $display("\n[TEST 2] Single non-zero coefficient");
        run_multiply(32'h00_00_00_01, 8'd127, "A=[1,0,0,0] X=127");

        // ── Test 3: Signed coefficients ───────────
        // A=[127,-1,-1,-1], X=1 → dot = 124
        $display("\n[TEST 3] Mixed signed coefficients");
        run_multiply(32'hFF_FF_FF_7F, 8'd1, "A=[127,-1,-1,-1] X=1");

        // ── Test 4: Zero input ────────────────────
        // A=[50,50,50,50], X=0 → dot = 0
        $display("\n[TEST 4] Zero input");
        run_multiply(32'h32_32_32_32, 8'd0, "A=[50,50,50,50] X=0");

        // ── Test 5: Back-to-back computations ─────
        $display("\n[TEST 5] Back-to-back computations");
        run_multiply(32'h02_02_02_02, 8'd10, "A=[2,2,2,2] X=10 (1st)");
        run_multiply(32'h02_02_02_02, 8'd20, "A=[2,2,2,2] X=20 (2nd)");

        // ── Test 6: Max positive values ───────────
        // A=[127,127,127,127], X=127 → dot = 4*127*127 = 64516
        $display("\n[TEST 6] Max positive values");
        run_multiply(32'h7F_7F_7F_7F, 8'd127, "A=[127,127,127,127] X=127");

        // ── Test 7: Negative X ────────────────────
        // A=[1,1,1,1], X=-1 (0xFF) → dot = -4
        $display("\n[TEST 7] Negative input X=-1");
        run_multiply(32'h01_01_01_01, 8'hFF, "A=[1,1,1,1] X=-1");

        // ── Test 8: Rounding ties (scaled DUT, half = 8) ──
        // dot = 8 -> 0.5 rounds up to 1 ; dot = -8 -> -0.5 rounds up to 0
        // dot = 24 -> 1.5 -> 2 ; dot = -24 -> -1.5 -> -1
        $display("\n[TEST 8] Rounding ties");
        run_multiply(32'h00_00_00_02, 8'd4,  "A=[2,0,0,0] X=4   (dot 8)");
        run_multiply(32'h00_00_00_02, 8'hFC, "A=[2,0,0,0] X=-4  (dot -8)");
        run_multiply(32'h00_00_00_06, 8'd4,  "A=[6,0,0,0] X=4   (dot 24)");
        run_multiply(32'h00_00_00_06, 8'hFC, "A=[6,0,0,0] X=-4  (dot -24)");

        // ── Test 9: Negative saturation / most negative values ──
        // A=[127]*4, X=-128 -> -65024 (scaled: saturates to -128)
        // A=[-128]*4, X=-128 -> +65536 (largest product, exact acc must hold it)
        $display("\n[TEST 9] Negative saturation and extreme products");
        run_multiply(32'h7F_7F_7F_7F, 8'h80, "A=[127,127,127,127] X=-128");
        run_multiply(32'h80_80_80_80, 8'h80, "A=[-128,-128,-128,-128] X=-128");

        $display("\n===== Testbench Complete: %0d PASS, %0d FAIL =====", n_pass, n_fail);
        $finish;
    end

endmodule
