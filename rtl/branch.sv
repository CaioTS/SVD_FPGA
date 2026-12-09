module branch #(
    parameter WIDTH = 8,
    parameter C     = 10,  // Vt columns  (x buffer depth)
    parameter R     = 10,  // Us rows     (m buffer depth)
    parameter V_WIDTH      = 2*WIDTH,  // width of the Vt-stage output v_b[n]
    parameter OUT_SHIFT_VT = 0,        // Vt-stage output shift (from weights/svd_scaling.svh)
    parameter OUT_SHIFT_US = 0         // Us-stage output shift (from weights/svd_scaling.svh)
)(
    input  clk,
    input  reset,
    input  x_clk,
    input  [WIDTH-1:0] x,
    input  x_wr_en,
    output [WIDTH:0] y,        // WIDTH+1 bits: branches are summed in svd_filter
    output y_done,
    output y_sat,              // 1 if this sample saturated in the Vt or Us stage (valid with y_done)

    input load_weight,
    input [WIDTH -1: 0] weight,
    input [1 + $clog2(R)-1:0] load_weight_addr
);
    logic start;
    assign start = x_wr_en;
    logic VTx_calc_done;
    wire [V_WIDTH - 1 : 0]Vtx_y;
    logic vt_sat, us_sat, vt_sat_reg;

    multiplier #(
        .N(C),
        .W_WIDTH(WIDTH),
        .X_WIDTH(WIDTH),
        .Y_WIDTH(V_WIDTH),
        .OUT_SHIFT(OUT_SHIFT_VT)
    ) 
    VTx (
        .clk(clk),
        .rst_n(reset),
        .start(start),
        .X(x),
        .Y(Vtx_y),
        .sat(vt_sat),
        .calc_done(VTx_calc_done),


        .load_weight(load_weight & ~load_weight_addr[$left(load_weight_addr)]),
        .weight(weight),
        .load_weight_addr(load_weight_addr[$clog2(C)-1 : 0])
    );  

    reg [V_WIDTH -1:0]  u_dout;
    reg [$clog2((R))-1:0] u_addr, u_wr_ptr;

    circ_buf #(
        .WIDTH (V_WIDTH),
        .DEPTH ((R))
    ) u_buf (
        .clk       (clk),
        .rst_n     (reset),
        .wr_en     (VTx_calc_done),
        .din       (Vtx_y),
        .read_addr (u_addr),
        .dout      (u_dout),
        .o_wr_ptr  (u_wr_ptr)
    );
 
    logic u_read_done;
    sparser #(
        .N(R),
        .DELTA(1)
    )
    u_sparser (
        .clk(clk),
        .rst_n(reset),
        .start(VTx_calc_done),
        .write_pointer(u_wr_ptr),
        .address(u_addr),
        .read_done(u_read_done)
    );
    multiplier #(
        .N(R),
        .W_WIDTH(WIDTH),
        .X_WIDTH(V_WIDTH),
        .Y_WIDTH(WIDTH+1),
        .OUT_SHIFT(OUT_SHIFT_US)
    ) US_VTX
    (
        .clk(clk),
        .rst_n(reset),
        .start(VTx_calc_done),
        //.A(Us),
        .X(u_dout),
        .Y(y),
        .sat(us_sat),
        .calc_done(y_done),
        

        .load_weight(load_weight & load_weight_addr[$left(load_weight_addr)]),
        .weight(weight),
        .load_weight_addr(load_weight_addr[$clog2(R)-1 : 0])    
        );  

    // Keep the Vt-stage saturation of this sample until its Us result is ready
    always_ff @(posedge clk or negedge reset) begin
        if (!reset)             vt_sat_reg <= 1'b0;
        else if (VTx_calc_done) vt_sat_reg <= vt_sat;
    end
    assign y_sat = vt_sat_reg | us_sat;

endmodule