`timescale 1ns/1ps
// Synthesis wrapper: nlms_shift_core with the debug outputs (dbg_y0/1, dbg_p, dbg_sh, wclip_cnt) left
// unconnected, so synthesis trims the debug-only logic. Use as the -top for the area/timing comparison.
module nlms_shift_top #(parameter L = 32, parameter FW = 16, parameter SH0 = 9)(
    input  wire                 clk,
    input  wire                 rst_n,
    input  wire                 sample_valid,
    input  wire signed [7:0]    d0, d1, x0, x1, x2,
    output wire                 out_valid,
    output wire signed [7:0]    e0, e1,
    output wire                 ready,
    input  wire                 wload_en,
    input  wire [8:0]           wload_addr,
    input  wire signed [FW+2:0] wload_data
);
    nlms_shift_core #(.L(L), .FW(FW), .SH0(SH0)) u (
        .clk(clk), .rst_n(rst_n), .sample_valid(sample_valid),
        .d0(d0), .d1(d1), .x0(x0), .x1(x1), .x2(x2),
        .out_valid(out_valid), .e0(e0), .e1(e1), .ready(ready),
        .wload_en(wload_en), .wload_addr(wload_addr), .wload_data(wload_data),
        .dbg_y0(), .dbg_y1(), .dbg_p(), .dbg_sh(), .wclip_cnt()
    );
endmodule
