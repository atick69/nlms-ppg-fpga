`timescale 1ns/1ps
// ============================================================================
// nlms_sign_core.v
// Stacked sign-sign LMS adaptive filter: w += sign(e)*sign(x)*2^(FW-MEXP).
// No divider, no shifter, no e*x multiplier, no power accumulator.
// Bit-exact mirror of nlms_fx('sign_sign', ...) in stageA_fixedpoint_sweep.m
// (B=8 -> DW=8, FW=16, MEXP=15: step = 2 LSB of the weight).
//
// Same serial schedule and port list as nlms_shift_core.v (minus dbg_p/dbg_sh):
//   IDLE -> MAC(ch0) -> ERR(ch0) -> UPD(ch0) -> MAC(ch1) -> ERR(ch1) -> UPD(ch1) -> DONE
//   cycles / sample = 1 + 2*(M + 1 + M) + 1 = 388 for M = 96
// ============================================================================
module nlms_sign_core #(
    parameter L    = 32,    // taps per axis
    parameter DW   = 8,     // data width (Q2.(DW-2))
    parameter FW   = 16,    // weight fractional bits
    parameter MEXP = 15     // step = 2^-MEXP in float units -> 2^(FW-MEXP) weight LSBs
)(
    input  wire                 clk,
    input  wire                 rst_n,          // synchronous, active low

    input  wire                 sample_valid,
    input  wire signed [DW-1:0] d0, d1,         // PPG ch1, ch2
    input  wire signed [DW-1:0] x0, x1, x2,     // ACC x,y,z

    output reg                  out_valid,      // 1-cycle pulse
    output reg  signed [DW-1:0] e0, e1,
    output wire                 ready,

    // optional weight preload (only while ready=1); addr = ch*3*L + tap
    input  wire                 wload_en,
    input  wire [8:0]           wload_addr,
    input  wire signed [FW+2:0] wload_data,

    // debug / status
    output reg  signed [23:0]   dbg_y0, dbg_y1,
    output reg  [31:0]          wclip_cnt
);

    localparam M    = 3*L;
    localparam TW   = $clog2(M);
    localparam AW   = $clog2(2*M);
    localparam WW   = FW + 3;                        // weight width
    localparam ACCW = WW + DW + $clog2(M) + 1;

    localparam signed [31:0] WMAX =  (32'sd1 <<< (WW-1)) - 1;
    localparam signed [31:0] WMIN = -(32'sd1 <<< (WW-1));
    localparam signed [31:0] STP  =  (32'sd1 <<< (FW-MEXP));
    localparam signed [31:0] EMAX =  (32'sd1 <<< (DW-1)) - 1;
    localparam signed [31:0] EMIN = -(32'sd1 <<< (DW-1));

    localparam [2:0] S_CLR = 3'd0, S_IDLE = 3'd1, S_MAC = 3'd2,
                     S_ERR = 3'd3, S_UPD  = 3'd4, S_DONE = 3'd5;

    reg [2:0]             state;
    reg                   ch;
    reg [TW-1:0]          tap;
    reg [AW-1:0]          clr_addr;

    reg signed [DW-1:0]   xbuf [0:M-1];          // [axis*L + k], k=0 newest
    reg signed [WW-1:0]   wmem [0:2*M-1];

    reg signed [DW-1:0]   d0_r, d1_r;
    reg signed [ACCW-1:0] acc;
    reg signed [DW-1:0]   e_cur, e0_r, e1_r;
    reg                   clip_any;

    assign ready = (state == S_IDLE);

    // ------------------------------------------------------------------ taps
    wire [AW-1:0]          raddr = (ch ? M : 0) + tap;
    wire signed [WW-1:0]   w_rd  = wmem[raddr];
    wire signed [DW-1:0]   x_rd  = xbuf[tap];

    // MAC
    wire signed [ACCW-1:0] prod = w_rd * x_rd;

    // ERR : y_quant = floor((acc + 2^(FW-1)) / 2^FW)
    localparam signed [ACCW-1:0] HALF = {{(ACCW-1){1'b0}}, 1'b1} << (FW-1);
    wire signed [ACCW-1:0] acc_rnd = acc + HALF;
    wire signed [ACCW-1:0] y_q     = acc_rnd >>> FW;
    wire signed [ACCW-1:0] d_sel   = ch ? {{(ACCW-DW){d1_r[DW-1]}}, d1_r}
                                        : {{(ACCW-DW){d0_r[DW-1]}}, d0_r};
    wire signed [ACCW-1:0] e_full  = d_sel - y_q;
    wire signed [DW-1:0]   e_clamp = (e_full > EMAX) ? EMAX[DW-1:0] :
                                     (e_full < EMIN) ? EMIN[DW-1:0] : e_full[DW-1:0];

    // UPD : w += sign(e)*sign(x)*STP, saturate.  sign(0) = 0 -> no change.
    wire               x_nz  = (x_rd != 0);
    wire               e_nz  = (e_cur != 0);
    wire               neg   = x_rd[DW-1] ^ e_cur[DW-1];
    wire signed [31:0] delta = (x_nz & e_nz) ? (neg ? -STP : STP) : 32'sd0;
    wire signed [31:0] w_nxt = w_rd + delta;
    wire               w_clip = (w_nxt > WMAX) || (w_nxt < WMIN);
    wire signed [WW-1:0] w_new = (w_nxt > WMAX) ? WMAX[WW-1:0] :
                                 (w_nxt < WMIN) ? WMIN[WW-1:0] : w_nxt[WW-1:0];

    // ------------------------------------------------------- weight memory
    wire                 mem_we = (state == S_CLR) | (state == S_UPD) |
                                  (state == S_IDLE & wload_en);
    wire [AW-1:0]        mem_wa = (state == S_CLR) ? clr_addr :
                                  (state == S_UPD) ? raddr    : wload_addr[AW-1:0];
    wire signed [WW-1:0] mem_wd = (state == S_CLR) ? {WW{1'b0}} :
                                  (state == S_UPD) ? w_new      : wload_data;
    always @(posedge clk)
        if (mem_we) wmem[mem_wa] <= mem_wd;

    // ------------------------------------------------------------- control
    integer a, k;
    always @(posedge clk) begin
        out_valid <= 1'b0;
        if (!rst_n) begin
            state     <= S_CLR;
            clr_addr  <= {AW{1'b0}};
            ch        <= 1'b0;
            tap       <= {TW{1'b0}};
            acc       <= {ACCW{1'b0}};
            clip_any  <= 1'b0;
            wclip_cnt <= 32'd0;
            e0 <= 0; e1 <= 0; e0_r <= 0; e1_r <= 0;
            for (k = 0; k < M; k = k + 1) xbuf[k] <= 0;
        end else begin
            case (state)
            S_CLR: begin
                clr_addr <= clr_addr + 1'b1;
                if (clr_addr == 2*M-1) state <= S_IDLE;
            end

            S_IDLE: if (sample_valid) begin
                d0_r <= d0;  d1_r <= d1;
                for (a = 0; a < 3; a = a + 1) begin
                    xbuf[a*L] <= (a == 0) ? x0 : (a == 1) ? x1 : x2;
                    for (k = 1; k < L; k = k + 1)
                        xbuf[a*L + k] <= xbuf[a*L + k - 1];
                end
                ch    <= 1'b0;
                tap   <= {TW{1'b0}};
                acc   <= {ACCW{1'b0}};
                state <= S_MAC;
            end

            S_MAC: begin
                acc <= acc + prod;
                if (tap == M-1) begin
                    tap   <= {TW{1'b0}};
                    state <= S_ERR;
                end else
                    tap <= tap + 1'b1;
            end

            S_ERR: begin
                e_cur    <= e_clamp;
                clip_any <= 1'b0;
                if (!ch) begin e0_r <= e_clamp; dbg_y0 <= y_q[23:0]; end
                else     begin e1_r <= e_clamp; dbg_y1 <= y_q[23:0]; end
                state  <= S_UPD;
            end

            S_UPD: begin
                clip_any <= clip_any | w_clip;
                if (tap == M-1) begin
                    if (clip_any | w_clip) wclip_cnt <= wclip_cnt + 1'b1;
                    tap <= {TW{1'b0}};
                    if (!ch) begin
                        ch    <= 1'b1;
                        acc   <= {ACCW{1'b0}};
                        state <= S_MAC;
                    end else
                        state <= S_DONE;
                end else
                    tap <= tap + 1'b1;
            end

            S_DONE: begin
                e0        <= e0_r;
                e1        <= e1_r;
                out_valid <= 1'b1;
                state     <= S_IDLE;
            end

            default: state <= S_CLR;
            endcase
        end
    end
endmodule
