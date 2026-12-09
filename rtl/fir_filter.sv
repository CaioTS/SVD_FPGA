module fir_filter #(
    parameter WIDTH = 16,
    parameter B     = 2,   // branches
    parameter C     = 80,  // Vt columns  (x buffer depth)
    parameter R     = 80, // Us rows     (m buffer depth)
    // Output scaling (L-infinity), generated in weights/fir_scaling.svh
    parameter OUT_SHIFT = 0
)(
    input  clk,
    input  reset,
    input  x_clk,
    input  [WIDTH-1:0] x,
    output [WIDTH-1:0] y,
    output y_done,
    output y_sat,      // 1 if y was saturated (valid with y_done)

    input load_weight,
    input [WIDTH -1: 0] weight,
    input [$clog2((R)*C)-1:0] load_weight_addr
);

    wire x_wr_en;
    reg [WIDTH -1:0] x_din , x_dout;
    reg [$clog2((R)*C)-1:0] x_addr, x_wr_ptr;

    circ_buf #(
        .WIDTH (WIDTH),
        .DEPTH ((R)*C)
    ) x_buf (
        .clk       (clk),
        .rst_n     (reset),
        .wr_en     (x_wr_en),
        .din       (x_din),
        .read_addr (x_addr),
        .dout      (x_dout),
        .o_wr_ptr  (x_wr_ptr)
    );

    always @ (posedge clk) begin
        x_din <= !load_weight ? x : 0;
    end


    logic sync_ff1, sync_ff2, sync_ff3;
    always_ff @(posedge clk or negedge reset) begin
        if (!reset) begin
            sync_ff1 <= 1'b0;
            sync_ff2 <= 1'b0;
            sync_ff3 <= 1'b0;
        end else begin
            sync_ff1 <= x_clk;   
            sync_ff2 <= sync_ff1; 
            sync_ff3 <= sync_ff2; 
        end
    end

    assign x_wr_en = sync_ff2 & ~sync_ff3; 

    logic read_done;

    sparser #(
        .N(C*R),
        .DELTA(1)
    )
    x_sparser (
        .clk(clk),
        .rst_n(reset),
        .start(x_wr_en),
        .write_pointer(x_wr_ptr),
        .address(x_addr),
        .read_done(read_done)
    );

    multiplier #(
        .N(C*R),
        .X_WIDTH(WIDTH),
        .W_WIDTH(WIDTH),
        .Y_WIDTH(WIDTH),
        .OUT_SHIFT(OUT_SHIFT)
    ) FIR_mult
    (
        .clk(clk),
        .rst_n(reset),
        .start(x_wr_en),
        //.A(W),
        .X(x_dout),
        .Y(y),
        .sat(y_sat),
        .calc_done(y_done),

        .load_weight(load_weight),
        .load_weight_addr(load_weight_addr),
        .weight(weight)

    );  

endmodule