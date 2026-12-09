`timescale 1ns/1ps
// ============================================================================
// tb_stress2.v -- directed two-channel stress test for BOTH cores, self-checking, with coverage requirements.
// Vectors: gen_vectors_stress2.m -> test_vectors_stress2/ (+ shift/ or sign/ for the expected values)
//
//   shift core:  iverilog -g2012 -o s2_shift rtl/nlms_shift_core.v tb/tb_stress2.v && vvp s2_shift
//   sign  core:  iverilog -g2012 -DSIGN -o s2_sign rtl/nlms_sign_core.v tb/tb_stress2.v && vvp s2_sign
//
// Checks per sample: e0,e1,dbg_y0,dbg_y1 (+ dbg_p, dbg_sh for the shift core).
// Checks per segment end: all weights of both channels, cumulative wclip_cnt.
// Preloads BOTH channels' weights at each segment start. Test FAILS (even with zero mismatches) unless every
// coverage item was hit: e=+127 clamp, e=-128 clamp, weights at +max and at -max, wclip_cnt>0,
// x==0 with e!=0, e==0 with x!=0, (shift) p==0 with e!=0.
// ============================================================================
module tb_stress2;
    parameter L = 32;
    localparam M = 3*L;
    localparam MAXN = 4096;
    localparam MAXSEG = 8;
`ifdef SIGN
    localparam EXPDIR = "test_vectors_stress2/sign";
`else
    localparam EXPDIR = "test_vectors_stress2/shift";
`endif

    reg clk = 1'b0, rst_n = 1'b0;
    always #5 clk = ~clk;

    reg                sample_valid = 1'b0;
    reg  signed [7:0]  d0 = 0, d1 = 0, x0 = 0, x1 = 0, x2 = 0;
    wire               out_valid, ready;
    wire signed [7:0]  e0, e1;
    reg                wload_en = 1'b0;
    reg  [8:0]         wload_addr = 0;
    reg  signed [18:0] wload_data = 0;
    wire signed [23:0] dbg_y0, dbg_y1;
    wire [31:0]        wclip_cnt;
`ifndef SIGN
    wire [22:0]        dbg_p;
    wire [3:0]         dbg_sh;
    nlms_shift_core #(.L(L)) dut (
        .clk(clk), .rst_n(rst_n), .sample_valid(sample_valid),
        .d0(d0), .d1(d1), .x0(x0), .x1(x1), .x2(x2),
        .out_valid(out_valid), .e0(e0), .e1(e1), .ready(ready),
        .wload_en(wload_en), .wload_addr(wload_addr), .wload_data(wload_data),
        .dbg_y0(dbg_y0), .dbg_y1(dbg_y1), .dbg_p(dbg_p), .dbg_sh(dbg_sh), .wclip_cnt(wclip_cnt));
`else
    nlms_sign_core #(.L(L)) dut (
        .clk(clk), .rst_n(rst_n), .sample_valid(sample_valid),
        .d0(d0), .d1(d1), .x0(x0), .x1(x1), .x2(x2),
        .out_valid(out_valid), .e0(e0), .e1(e1), .ready(ready),
        .wload_en(wload_en), .wload_addr(wload_addr), .wload_data(wload_data),
        .dbg_y0(dbg_y0), .dbg_y1(dbg_y1), .wclip_cnt(wclip_cnt));
`endif

    integer d_a   [0:2*MAXN-1];
    integer x_a   [0:3*MAXN-1];
    integer seg_a [0:MAXSEG-1];
    integer w0_a  [0:2*M*MAXSEG-1];
    integer e_a   [0:2*MAXN-1];
    integer y_a   [0:2*MAXN-1];
    integer p_a   [0:2*MAXN-1];
    integer s_a   [0:2*MAXN-1];
    integer w1_a  [0:M*MAXSEG-1];
    integer w2_a  [0:M*MAXSEG-1];
    integer wc_a  [0:MAXSEG-1];
    integer rd_count;
    reg [8*128-1:0] fname;

    task read_int(input integer fd, output integer val, output integer ok);
        integer c; integer neg;
        begin
            val = 0; neg = 0; ok = 0;
            c = $fgetc(fd);
            while (c != -1 && !((c >= 48 && c <= 57) || c == 45)) c = $fgetc(fd);
            if (c != -1) begin
                ok = 1;
                if (c == 45) begin neg = 1; c = $fgetc(fd); end
                while (c >= 48 && c <= 57) begin
                    val = val*10 + (c - 48);
                    c = $fgetc(fd);
                end
                if (neg) val = -val;
            end
        end
    endtask

    task load(input integer which, input [8*128-1:0] path);
        integer v, ok, fd;
        begin
            rd_count = 0;
            fd = $fopen(path, "r");
            if (fd == 0) begin $display("ERROR: cannot open %0s (run from the folder containing test_vectors_stress2/)", path); $finish; end
            read_int(fd, v, ok);
            while (ok) begin
                case (which)
                    0: d_a[rd_count] = v;   1: x_a[rd_count] = v;   2: seg_a[rd_count] = v;
                    3: w0_a[rd_count] = v;  4: e_a[rd_count] = v;   5: y_a[rd_count] = v;
                    6: p_a[rd_count] = v;   7: s_a[rd_count] = v;   8: w1_a[rd_count] = v;
                    9: w2_a[rd_count] = v; 10: wc_a[rd_count] = v;
                endcase
                rd_count = rd_count + 1;
                read_int(fd, v, ok);
            end
            $fclose(fd);
        end
    endtask

    integer N, nseg, n, t, k, errors, first_bad, timeout;
    integer sat_pos, sat_neg;
    integer cov_epos, cov_eneg, cov_xz_enz, cov_ez_xnz, cov_p0;

    task err(input integer nn, input [8*10-1:0] what, input integer got, input integer exp);
        begin
            errors = errors + 1;
            if (first_bad < 0) first_bad = nn;
            if (errors <= 10) $display("MISMATCH sample %0d  %0s : RTL=%0d  MATLAB=%0d", nn, what, got, exp);
        end
    endtask

    task check_segment_end(input integer nn, input integer kk);
        integer tt, got;
        begin
            for (tt = 0; tt < M; tt = tt + 1) begin
                got = dut.wmem[tt];
                if (got !== w1_a[tt*nseg + kk]) err(nn, "w_ch1", got, w1_a[tt*nseg + kk]);
                if (got == 262143)  sat_pos = sat_pos + 1;
                if (got == -262144) sat_neg = sat_neg + 1;
                got = dut.wmem[M + tt];
                if (got !== w2_a[tt*nseg + kk]) err(nn, "w_ch2", got, w2_a[tt*nseg + kk]);
                if (got == 262143)  sat_pos = sat_pos + 1;
                if (got == -262144) sat_neg = sat_neg + 1;
            end
            if (wclip_cnt !== wc_a[kk]) err(nn, "wclip_cnt", wclip_cnt, wc_a[kk]);
        end
    endtask

    initial begin
        errors = 0; first_bad = -1; sat_pos = 0; sat_neg = 0;
        cov_epos = 0; cov_eneg = 0; cov_xz_enz = 0; cov_ez_xnz = 0; cov_p0 = 0;

        $sformat(fname, "test_vectors_stress2/d_s2.txt");    load(0, fname); N = rd_count / 2;
        $sformat(fname, "test_vectors_stress2/X_s2.txt");    load(1, fname);
        $sformat(fname, "test_vectors_stress2/seg_s2.txt");  load(2, fname); nseg = rd_count;
        $sformat(fname, "test_vectors_stress2/w0_s2.txt");   load(3, fname);
        $sformat(fname, "%0s/e_s2.txt", EXPDIR);             load(4, fname);
        $sformat(fname, "%0s/y_s2.txt", EXPDIR);             load(5, fname);
        $sformat(fname, "%0s/p_s2.txt", EXPDIR);             load(6, fname);
        $sformat(fname, "%0s/sh_s2.txt", EXPDIR);            load(7, fname);
        $sformat(fname, "%0s/w_s2_ch1.txt", EXPDIR);         load(8, fname);
        $sformat(fname, "%0s/w_s2_ch2.txt", EXPDIR);         load(9, fname);
        $sformat(fname, "%0s/wclip_s2.txt", EXPDIR);         load(10, fname);
        $display("Loaded %0d samples, %0d segments (%0s)", N, nseg, EXPDIR);

        repeat (4) @(negedge clk);
        rst_n = 1'b1;
        @(negedge clk);
        while (!ready) @(negedge clk);

        k = 0;
        for (n = 0; n < N; n = n + 1) begin
            if (k < nseg && n == seg_a[k]) begin            // new segment: preload both channels
                for (t = 0; t < 2*M; t = t + 1) begin
                    wload_en = 1'b1; wload_addr = t; wload_data = w0_a[k*2*M + t];
                    @(negedge clk);
                end
                wload_en = 1'b0;
                k = k + 1;
            end
            d0 = d_a[n*2]; d1 = d_a[n*2 + 1];
            x0 = x_a[n*3]; x1 = x_a[n*3 + 1]; x2 = x_a[n*3 + 2];
            sample_valid = 1'b1;
            @(negedge clk);
            sample_valid = 1'b0;
            timeout = 0;
            @(negedge clk);
            while (!out_valid && timeout < 2000) begin @(negedge clk); timeout = timeout + 1; end
            if (!out_valid) begin $display("TIMEOUT at sample %0d", n); $finish; end

            if (e0 !== e_a[n*2])         err(n, "e_ch1", e0, e_a[n*2]);
            if (e1 !== e_a[n*2 + 1])     err(n, "e_ch2", e1, e_a[n*2 + 1]);
            if (dbg_y0 !== y_a[n*2])     err(n, "y_ch1", dbg_y0, y_a[n*2]);
            if (dbg_y1 !== y_a[n*2 + 1]) err(n, "y_ch2", dbg_y1, y_a[n*2 + 1]);
`ifndef SIGN
            if (dbg_p  !== p_a[n*2])     err(n, "p", dbg_p, p_a[n*2]);
            if (dbg_sh !== s_a[n*2])     err(n, "shift", dbg_sh, s_a[n*2]);
            if (dbg_p == 0 && (e0 != 0 || e1 != 0)) cov_p0 = cov_p0 + 1;
`else
            cov_p0 = cov_p0 + 1;                              // not applicable to the sign core
`endif
            if (e0 == 127 || e1 == 127)   cov_epos = cov_epos + 1;
            if (e0 == -128 || e1 == -128) cov_eneg = cov_eneg + 1;
            if (x0 == 0 && x1 == 0 && x2 == 0 && (e0 != 0 || e1 != 0)) cov_xz_enz = cov_xz_enz + 1;
            if ((x0 != 0 || x1 != 0 || x2 != 0) && e0 == 0 && e1 == 0) cov_ez_xnz = cov_ez_xnz + 1;

            @(negedge clk);   // let the DUT return to IDLE
            if ((k < nseg && n + 1 == seg_a[k]) || n == N - 1) check_segment_end(n, k - 1);
        end

        $display("-----------------------------------------------");
        $display("Samples %0d | wclip_cnt (RTL) %0d | weights at +max %0d, at -max %0d (segment ends)", N, wclip_cnt, sat_pos, sat_neg);
        $display("Coverage: e=+127 %0d, e=-128 %0d, x==0&e!=0 %0d, e==0&x!=0 %0d, p==0&e!=0 %0d", cov_epos, cov_eneg, cov_xz_enz, cov_ez_xnz, cov_p0);
        if (errors != 0)
            $display("FAIL: %0d mismatches, first at sample %0d", errors, first_bad);
        else if (cov_epos == 0 || cov_eneg == 0 || cov_xz_enz == 0 || cov_ez_xnz == 0 || cov_p0 == 0 ||
                 sat_pos == 0 || sat_neg == 0 || wclip_cnt == 0)
            $display("FAIL: no mismatches but a coverage requirement was not met (test is not exercising everything)");
        else
            $display("SUCCESS: matched MATLAB bit-for-bit and all coverage requirements met");
        $finish;
    end
endmodule
