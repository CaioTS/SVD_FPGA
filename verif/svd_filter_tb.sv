`timescale 1ns/1ps
`include "../weights/svd_scaling.svh"   // SVD_OUT_SHIFT_VT/US, generated with the weights

typedef enum logic [1:0] {
    IMPULSE = 2'd0,
    HARMONIC = 2'd1,
    CHIRP = 2'd2,
    HARMONIC_DEC = 2'd3
} file_sel_t;

file_sel_t file_sel;


module svd_filter_tb;

    // ─────────────────────────────────────────────
    // Parameters
    // ─────────────────────────────────────────────
    parameter WIDTH = 8;
    parameter B     = 2;
    parameter C     = 64;
    parameter R     = 101;
    parameter OUT_SHIFT_VT = `SVD_OUT_SHIFT_VT;
    parameter OUT_SHIFT_US = `SVD_OUT_SHIFT_US;

    // ─────────────────────────────────────────────
    // DUT Signals
    // ─────────────────────────────────────────────
    reg                  clk;
    reg                  reset;
    reg                  x_clk;
    reg x_clk_en;
    reg  signed [WIDTH-1:0]     x;
    wire signed [WIDTH-1:0]     y;
    wire                        y_sat;

    integer idx;
    integer cycle_cnt;

    reg load_weight;
    reg signed [WIDTH -1: 0] weight;
    reg [$clog2(B) + 1 + $clog2($max(R,C))-1:0] load_weight_addr;

    // ─────────────────────────────────────────────
    // Clock Generation
    // clk   : 10ns period (50 MHz)
    // x_clk :  period (400 Hz) — Much Slower
    // ─────────────────────────────────────────────
    initial begin 
        clk = 0;
        cycle_cnt = 0;    
    end
    always #5  clk   = ~clk; 

    initial x_clk = 0;
    initial x_clk_en = 0;
    always #5000 x_clk = (x_clk_en) ? ~x_clk : 0;

    // ─────────────────────────────────────────────
    // DUT Instantiation
    // ─────────────────────────────────────────────
    svd_filter
        #(
        .WIDTH(WIDTH),
        .B(B),
        .C(C),
        .R(R),
        .OUT_SHIFT_VT(OUT_SHIFT_VT),
        .OUT_SHIFT_US(OUT_SHIFT_US)
        )
    dut (
        .clk   (clk),
        .reset (reset),   
        .x_clk (x_clk),
        .x     (x),
        .y     (y),
        .y_done(y_done),
        .y_sat (y_sat),

        .load_weight(load_weight),
        .weight(weight),
        .load_weight_addr(load_weight_addr)
    );

    // ─────────────────────────────────────────────
    // Tasks
    // ─────────────────────────────────────────────

    //Cycle counter 
    always @ (posedge x_clk)cycle_cnt = 0;
    always @ (posedge clk) cycle_cnt = cycle_cnt+1;
    //

    logic signed [WIDTH-1:0] B0_VT [0:(C)-1];
    logic signed [WIDTH-1:0] B0_US [0:(R)-1];

    logic signed [WIDTH-1:0] B1_VT [0:(C)-1];
    logic signed [WIDTH-1:0] B1_US [0:(R)-1];

    logic [1:0] sel;
    task load_weights;
        begin
        
        $readmemh("../weights/B0US_weights.hex", B0_US);
        $readmemh("../weights/B0VT_weights.hex", B0_VT);
        $readmemh("../weights/B1US_weights.hex", B1_US);
        $readmemh("../weights/B1VT_weights.hex", B1_VT);

        load_weight = 1'b1;

        #100us;
        @ (posedge clk);

        for (int i = 0; i < C; i ++) begin
            //B0 is branch = 0 and selector = 1 so 10
            sel = 2'b00;
            weight <= B0_VT[i];
            load_weight_addr <= {sel,$clog2($max(R,C))'(i)};
            @ (posedge clk);
        end

        for (int i = 0; i < R; i ++) begin
            //B0 is branch = 0 and selector = 1 so 10
            sel = 2'b01;
            weight <= B0_US[i];
            load_weight_addr <= {sel,$clog2($max(R,C))'(i)};
            @ (posedge clk);
        end

        for (int i = 0; i < C; i ++) begin
            //B0 is branch = 0 and selector = 1 so 10
            sel = 2'b10;
            weight <= B1_VT[i];
            load_weight_addr <= {sel,$clog2($max(R,C))'(i)};
            @ (posedge clk);
        end

        for (int i = 0; i < R; i ++) begin
            //B0 is branch = 0 and selector = 1 so 10
            sel = 2'b11;
            weight <= B1_US[i];
            load_weight_addr <= {sel,$clog2($max(R,C))'(i)};
            @ (posedge clk);
        end

        /*for (int i = 0; i< R*C ; i++) begin
            load_weight_addr <= i;
            weight <= W_param[i];
            @(posedge clk);
        end
        */
        load_weight = 1'b0;
        load_weight_addr = 0;
        load_weight = 0;
        #100us;
        @(posedge clk);
        end
    endtask


    // Apply reset
    task apply_reset;
        begin
            reset = 0;          // active low
            x     = 0;
            sample_idx = 0;
            ignore_first_sample = 1;
            repeat(4) @(posedge clk);
            reset = 1;
            @(posedge clk);
            $display("[%0t] Reset released", $time);
        end
    endtask

    // Send one sample on x_clk
    task send_sample;
        input [WIDTH-1:0] sample;
        begin
            @(posedge x_clk);
            x = sample;
            $display("[%0t] Input x = %0d (0x%02h)", $time, sample, sample);
        end
    endtask

    // Wait N system clock cycles
    task wait_cycles;
        input integer n;
        begin
            repeat(n) @(posedge clk);
        end
    endtask

    // ─────────────────────────────────────────────
    // Output Monitor
    // ─────────────────────────────────────────────
    /*always @(posedge clk) begin
        if (reset)
            $display("[%0t]   --> y = %0d (0x%02h)", $time, y, y);
    end
    */
    // ─────────────────────────────────────────────
    // Test Sequence
    // ─────────────────────────────────────────────
    integer i;
    parameter N_SAMPLES = 1000;


integer fd_impulse, fd_harmonic, fd_chirp,fd;
integer sample_idx;
logic ignore_first_sample;

logic [WIDTH-1:0] sample_mem [0:N_SAMPLES-1];


    always @(file_sel) begin
        string path_str = "";
        string full_path;
        case (file_sel)
            IMPULSE:      begin path_str = "impulse";      $readmemh("../python/impulse.hex", sample_mem);  end
            HARMONIC:     begin path_str = "harmonic";     $readmemh("../python/harmonic.hex", sample_mem); end
            CHIRP:        begin path_str = "chirp";        $readmemh("../python/chirp.hex", sample_mem);    end
            HARMONIC_DEC: begin path_str = "harmonic_dec"; $readmemh("../python/harmonic_dec.hex", sample_mem); end
            default:      begin path_str = "impulse";      $readmemh("../python/impulse.hex", sample_mem);  end
        endcase
        full_path = {"SVD_results_", path_str , ".txt"};
        fd = $fopen(full_path, "w");
        if (fd == 0) begin
            $display("ERROR: could not open results.txt");
            $finish;
        end
        $fdisplay(fd, "idx, x, y, cycle_cnt, sat"); 


    end

    // Sample on the clock edge after y_done rises: y and y_done are updated by the
    // same edge, so reading y at posedge y_done is a simulation race.
    always @(posedge clk) if (y_done) begin
        
        $display("Output y = %d  (x = %d)", y, sample_mem[sample_idx]);
        $fdisplay(fd, "%0d, %0d, %0d ,%0d, %0d", sample_idx, $signed(sample_mem[sample_idx]), y, cycle_cnt, y_sat);
        sample_idx <= sample_idx + 1;
    end

    // Close file cleanly at end of simulation
    final begin
        $fclose(fd);
    end


    initial begin
        $dumpfile(`VCD_FILE);
        /*for (idx = 0; idx < (R)*C; idx = idx + 1) begin 
            $dumpvars(0, dut.x_buf.uut.ram_block[idx]); 
            end
        */
        //for (idx = 0; idx< C; idx = idx +1) $dumpvars(0, dut.b_0.Vt[idx]);
            
        //for (idx = 0; idx< R; idx = idx +1) $dumpvars(0, dut.b_0.Us[idx]);
        
        $dumpvars(0);

        $display("===== SVD Filter Testbench Start =====");
        $display("OUT_SHIFT_VT = %0d, OUT_SHIFT_US = %0d", OUT_SHIFT_VT, OUT_SHIFT_US);
        if (`SVD_WIDTH != WIDTH)
            $display("WARNING: svd_scaling.svh was generated for WIDTH = %0d, TB uses %0d", `SVD_WIDTH, WIDTH);

        // ── Test 1: Reset Behaviour ──────────────
        $display("\n[TEST 1] Reset check");
        apply_reset();
        wait_cycles(10000);
        if (y === 0)
            $display("PASS: y = 0 after reset");
        else
            $display("FAIL: y = %0d after reset (expected 0)", y);

        
        load_weights();

        //for ( i=0 ;i <80*81 ; i++)begin
        //    send_sample(0);
        //end

        x_clk_en = 1;

        //File Selector 
        file_sel = HARMONIC_DEC;
        @ (posedge clk);
        for ( i = 0; i < N_SAMPLES; i++) begin
        send_sample(sample_mem[i]);
        end

        wait_cycles(500);
         
        $display("\n===== Testbench Complete =====");
        $finish;
    end

endmodule