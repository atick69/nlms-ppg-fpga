`timescale 1ns/1ps
// Synthesis wrapper: nlms_sign_core with the debug outputs (dbg_y0/1, wclip_cnt) left unconnected.
module nlms_sign_top #(parameter L = 32, parameter DW = 8, parameter FW = 16, parameter MEXP = 15)(
    input  wire                 clk,
    input  wire                 rst_n,
    input  wire                 sample_valid,
    input  wire signed [DW-1:0] d0, d1, x0, x1, x2,
    output wire                 out_valid,
    output wire signed [DW-1:0] e0, e1,
    output wire                 ready,
    input  wire                 wload_en,
    input  wire [8:0]           wload_addr,
    input  wire signed [FW+2:0] wload_data
);
    nlms_sign_core #(.L(L), .DW(DW), .FW(FW), .MEXP(MEXP)) u (
        .clk(clk), .rst_n(rst_n), .sample_valid(sample_valid),
        .d0(d0), .d1(d1), .x0(x0), .x1(x1), .x2(x2),
        .out_valid(out_valid), .e0(e0), .e1(e1), .ready(ready),
        .wload_en(wload_en), .wload_addr(wload_addr), .wload_data(wload_data),
        .dbg_y0(), .dbg_y1(), .wclip_cnt()
    );
endmodule
