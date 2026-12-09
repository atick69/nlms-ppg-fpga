`timescale 1ns/1ps
// ============================================================================
// nlms_shift_core.v
// Stacked NLMS adaptive filter, divider-free (bit-shift normalisation).
// Bit-exact mirror of nlms_int_core() in MATLAB_FINAL_MASTER.m
//
//   3 ACC axes x L taps (default 96 taps), 2 PPG channels
//   data   : 8-bit signed  (Q2.6)
//   weights: 19-bit signed (Q3.16), saturating
//   shift  : sh = max(0, floor(log2(p)) - SH0),  p = sum(buf^2)
//   update : w += (e*buf + 2^(sh-1)) >>> sh      (round-half-up)
//
// Architecture: ONE shared MAC, fully serial over taps. Sample rate is only
// 125 Hz, so area is what matters, not speed.
//   cycles / sample = 1 + 2*(M + 1 + M) + 1 = 388 for M = 96
//   -> any clock above ~50 kHz keeps up with 125 Hz.
//
// Per-sample schedule:
//   IDLE -> MAC(ch0) -> ERR(ch0) -> UPD(ch0) -> MAC(ch1) -> ERR(ch1) -> UPD(ch1) -> DONE
//   p = sum(buf^2) is accumulated for free during MAC(ch0) and reused for ch1
//   (both channels see the same ACC buffer).
// ============================================================================
module nlms_shift_core #(
    parameter L   = 32,     // taps per axis
    parameter FW  = 16,     // weight fractional bits
    parameter SH0 = 9       // round(log2(mu*2^FW)); mu = 0.01, FW = 16 -> 9
)(
    input  wire                 clk,
    input  wire                 rst_n,          // synchronous, active low

    // ---- sample interface (one pulse of sample_valid when ready=1) ----
    input  wire                 sample_valid,
    input  wire signed [7:0]    d0, d1,         // PPG ch1, ch2 (filtered, Q2.6)
    input  wire signed [7:0]    x0, x1, x2,     // ACC x,y,z    (filtered, Q2.6)

    // ---- result ----
    output reg                  out_valid,      // 1-cycle pulse
    output reg  signed [7:0]    e0, e1,         // cleaned PPG ch1, ch2
    output wire                 ready,          // 1 = can accept sample_valid

    // ---- optional weight preload (only while ready=1) ----
    // addr = ch*3*L + tap   (ch0: 0..M-1, ch1: M..2M-1)
    input  wire                 wload_en,
    input  wire [8:0]           wload_addr,
    input  wire signed [FW+2:0] wload_data,

    // ---- debug / status ----
    output reg  signed [23:0]   dbg_y0, dbg_y1, // y_quant per channel
    output reg  [22:0]          dbg_p,          // sum(buf^2)
    output reg  [3:0]           dbg_sh,         // right-shift amount
    output reg  [31:0]          wclip_cnt       // (sample,channel) events with >=1 weight saturated
);

    localparam M    = 3*L;
    localparam TW   = $clog2(M);
    localparam AW   = $clog2(2*M);
    localparam WW   = FW + 3;                    // weight width (19)
    localparam ACCW = 36;
    localparam PW   = 16 + $clog2(M);            // p width (23)

    localparam signed [31:0] WMAX =  (32'sd1 <<< (WW-1)) - 1;   //  262143
    localparam signed [31:0] WMIN = -(32'sd1 <<< (WW-1));       // -262144

    localparam [2:0] S_CLR = 3'd0, S_IDLE = 3'd1, S_MAC = 3'd2,
                     S_ERR = 3'd3, S_UPD  = 3'd4, S_DONE = 3'd5;

    reg [2:0]             state;
    reg                   ch;
    reg [TW-1:0]          tap;
    reg [AW-1:0]          clr_addr;

    reg signed [7:0]      xbuf [0:M-1];          // [axis*L + k], k=0 newest
    reg signed [WW-1:0]   wmem [0:2*M-1];        // maps to distributed RAM / BRAM

    reg signed [7:0]      d0_r, d1_r;
    reg signed [ACCW-1:0] acc;
    reg [PW-1:0]          p_acc;
    reg signed [7:0]      e_cur, e0_r, e1_r;
    reg [3:0]             sh_cur;
    reg                   clip_any;

    assign ready = (state == S_IDLE);

    // ------------------------------------------------------------------ taps
    wire [AW-1:0]          raddr = (ch ? M : 0) + tap;
    wire signed [WW-1:0]   w_rd  = wmem[raddr];
    wire signed [7:0]      x_rd  = xbuf[tap];

    // MAC
    wire signed [ACCW-1:0] prod = w_rd * x_rd;
    wire        [15:0]     sq   = x_rd * x_rd;

    // ERR : y_quant = floor((acc + 2^(FW-1)) / 2^FW)
    wire signed [ACCW-1:0] acc_rnd = acc + (36'sd1 <<< (FW-1));
    wire signed [ACCW-1:0] y_q     = acc_rnd >>> FW;
    wire signed [ACCW-1:0] d_sel   = ch ? {{(ACCW-8){d1_r[7]}}, d1_r}
                                        : {{(ACCW-8){d0_r[7]}}, d0_r};
    wire signed [ACCW-1:0] e_full  = d_sel - y_q;
    wire signed [7:0]      e_clamp = (e_full >  127) ?  8'sd127 :
                                     (e_full < -128) ? -8'sd128 : e_full[7:0];

    // shift amount from p (priority encoder, floor(log2(p)))
    reg [4:0] hb;
    integer   b;
    always @* begin
        hb = 5'd0;
        for (b = 0; b < PW; b = b + 1)
            if (p_acc[b]) hb = b[4:0];
    end
    wire [4:0] sh_raw = (hb > SH0) ? (hb - SH0) : 5'd0;
    wire [3:0] sh_new = (p_acc == 0) ? 4'd15 : sh_raw[3:0];   // p==0 -> upd is 0 anyway

    // UPD : w += (e*x + 2^(sh-1)) >>> sh, saturate
    wire signed [15:0] upd   = e_cur * x_rd;
    wire signed [31:0] upd32 = upd;
    wire signed [31:0] upd_r = (sh_cur == 0) ? upd32
                             : ((upd32 + (32'sd1 <<< (sh_cur - 1))) >>> sh_cur);
    wire signed [31:0] w_nxt = w_rd + upd_r;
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
            p_acc     <= {PW{1'b0}};
            clip_any  <= 1'b0;
            wclip_cnt <= 32'd0;
            e0 <= 8'sd0; e1 <= 8'sd0; e0_r <= 8'sd0; e1_r <= 8'sd0;
            for (k = 0; k < M; k = k + 1) xbuf[k] <= 8'sd0;
        end else begin
            case (state)
            S_CLR: begin                         // zero all weights (2M cycles)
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
                p_acc <= {PW{1'b0}};
                state <= S_MAC;
            end

            S_MAC: begin
                acc <= acc + prod;
                if (!ch) p_acc <= p_acc + sq;    // p only needed once per sample
                if (tap == M-1) begin
                    tap   <= {TW{1'b0}};
                    state <= S_ERR;
                end else
                    tap <= tap + 1'b1;
            end

            S_ERR: begin
                e_cur    <= e_clamp;
                sh_cur   <= sh_new;
                clip_any <= 1'b0;
                if (!ch) begin e0_r <= e_clamp; dbg_y0 <= y_q[23:0]; end
                else     begin e1_r <= e_clamp; dbg_y1 <= y_q[23:0]; end
                dbg_p  <= p_acc[22:0];
                dbg_sh <= sh_new;
                state  <= S_UPD;
            end

            S_UPD: begin                         // weight write happens in mem block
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
