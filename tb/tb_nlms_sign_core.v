`timescale 1ns/1ps
// Self-checking testbench for nlms_sign_core against MATLAB golden vectors
// (gen_vectors_sign_sign.m -> test_vectors_sign/).
//   STRESS = 0 : d_int, X_int, e_int_expected, y_quant, weight_snapshots_ch1/ch2
//   STRESS = 1 : d_stress, X_stress, w0_stress, e_stress_expected, y_stress, w_stress_snapshots (ch1 only)
// Run from the folder that CONTAINS test_vectors_sign/ :
//   iverilog -g2012 -o sim nlms_sign_core.v tb_nlms_sign_core.v && vvp sim
//   iverilog -g2012 -P tb_nlms_sign_core.STRESS=1 -o sim_s nlms_sign_core.v tb_nlms_sign_core.v && vvp sim_s
module tb_nlms_sign_core;
    parameter STRESS = 0;
    parameter L      = 32;
    localparam M     = 3*L;
    localparam MAXN  = 65536;
    localparam MAXSN = 128;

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

    nlms_sign_core #(.L(L)) dut (
        .clk(clk), .rst_n(rst_n),
        .sample_valid(sample_valid),
        .d0(d0), .d1(d1), .x0(x0), .x1(x1), .x2(x2),
        .out_valid(out_valid), .e0(e0), .e1(e1), .ready(ready),
        .wload_en(wload_en), .wload_addr(wload_addr), .wload_data(wload_data),
        .dbg_y0(dbg_y0), .dbg_y1(dbg_y1), .wclip_cnt(wclip_cnt)
    );

    integer d_a  [0:2*MAXN-1];
    integer x_a  [0:3*MAXN-1];
    integer e_a  [0:2*MAXN-1];
    integer y_a  [0:2*MAXN-1];
    integer w0_a [0:M-1];
    integer w1_a [0:M*MAXSN-1];
    integer w2_a [0:M*MAXSN-1];
    integer rd_count;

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

    task load(input integer which, input integer fd);
        integer v, ok;
        begin
            rd_count = 0;
            if (fd == 0) begin
                $display("ERROR: cannot open file for slot %0d (run from the folder that contains test_vectors_sign/)", which);
                $finish;
            end
            read_int(fd, v, ok);
            while (ok) begin
                case (which)
                    0: d_a [rd_count] = v;
                    1: x_a [rd_count] = v;
                    2: e_a [rd_count] = v;
                    3: y_a [rd_count] = v;
                    6: w0_a[rd_count] = v;
                    7: w1_a[rd_count] = v;
                    8: w2_a[rd_count] = v;
                endcase
                rd_count = rd_count + 1;
                read_int(fd, v, ok);
            end
            $fclose(fd);
        end
    endtask

    integer N, ncol, nsnap1, nsnap2, n, t, errors, first_bad;
    integer sat, wv, timeout;

    task err(input integer nn, input [8*10-1:0] what, input integer got, input integer exp);
        begin
            errors = errors + 1;
            if (first_bad < 0) first_bad = nn;
            if (errors <= 10)
                $display("MISMATCH sample %0d  %0s : RTL=%0d  MATLAB=%0d", nn, what, got, exp);
        end
    endtask

    task check_weights(input integer nn, input integer col1, input integer col2);
        integer tt, got;
        begin
            for (tt = 0; tt < M; tt = tt + 1) begin
                got = dut.wmem[tt];
                if (got !== w1_a[tt*nsnap1 + col1]) err(nn, "w_ch1", got, w1_a[tt*nsnap1 + col1]);
                if (!STRESS) begin
                    got = dut.wmem[M + tt];
                    if (got !== w2_a[tt*nsnap2 + col2]) err(nn, "w_ch2", got, w2_a[tt*nsnap2 + col2]);
                end
            end
        end
    endtask

    initial begin
        errors = 0; first_bad = -1;
        ncol = STRESS ? 1 : 2;

        if (!STRESS) begin
            load(0, $fopen("test_vectors_sign/d_int.txt", "r"));              N = rd_count / 2;
            load(1, $fopen("test_vectors_sign/X_int.txt", "r"));
            load(2, $fopen("test_vectors_sign/e_int_expected.txt", "r"));
            load(3, $fopen("test_vectors_sign/y_quant.txt", "r"));
            load(7, $fopen("test_vectors_sign/weight_snapshots_ch1.txt", "r")); nsnap1 = rd_count / M;
            load(8, $fopen("test_vectors_sign/weight_snapshots_ch2.txt", "r")); nsnap2 = rd_count / M;
        end else begin
            load(0, $fopen("test_vectors_sign/d_stress.txt", "r"));           N = rd_count;
            load(1, $fopen("test_vectors_sign/X_stress.txt", "r"));
            load(2, $fopen("test_vectors_sign/e_stress_expected.txt", "r"));
            load(3, $fopen("test_vectors_sign/y_stress.txt", "r"));
            load(6, $fopen("test_vectors_sign/w0_stress.txt", "r"));
            load(7, $fopen("test_vectors_sign/w_stress_snapshots.txt", "r")); nsnap1 = rd_count / M;
        end
        $display("Loaded %0d samples (STRESS=%0d)", N, STRESS);

        repeat (4) @(negedge clk);
        rst_n = 1'b1;
        @(negedge clk);
        while (!ready) @(negedge clk);

        if (STRESS) begin
            for (t = 0; t < M; t = t + 1) begin
                wload_en = 1'b1; wload_addr = t; wload_data = w0_a[t];
                @(negedge clk);
            end
            wload_en = 1'b0;
        end

        for (n = 0; n < N; n = n + 1) begin
            d0 = d_a[n*ncol];
            d1 = STRESS ? 8'sd0 : d_a[n*ncol + 1];
            x0 = x_a[n*3]; x1 = x_a[n*3 + 1]; x2 = x_a[n*3 + 2];
            sample_valid = 1'b1;
            @(negedge clk);
            sample_valid = 1'b0;

            timeout = 0;
            @(negedge clk);
            while (!out_valid && timeout < 2000) begin @(negedge clk); timeout = timeout + 1; end
            if (!out_valid) begin $display("TIMEOUT at sample %0d", n); $finish; end

            if (e0 !== e_a[n*ncol])     err(n, "e_ch1", e0, e_a[n*ncol]);
            if (dbg_y0 !== y_a[n*ncol]) err(n, "y_ch1", dbg_y0, y_a[n*ncol]);
            if (!STRESS) begin
                if (e1 !== e_a[n*2 + 1])     err(n, "e_ch2", e1, e_a[n*2 + 1]);
                if (dbg_y1 !== y_a[n*2 + 1]) err(n, "y_ch2", dbg_y1, y_a[n*2 + 1]);
            end

            if (!STRESS && ((n + 1) % 1000 == 0))
                check_weights(n, (n + 1) / 1000, (n + 1) / 1000);

            @(negedge clk);
        end

        check_weights(N - 1, nsnap1 - 1, nsnap2 - 1);

        $display("-----------------------------------------------");
        $display("Samples: %0d   weight-clip events (RTL): %0d", N, wclip_cnt);
        if (STRESS) begin
            sat = 0;
            for (t = 0; t < M; t = t + 1) begin
                wv = dut.wmem[t];
                if (wv == 262143 || wv == -262144) sat = sat + 1;
            end
            $display("Saturated ch1 weights at end: %0d", sat);
        end
        if (errors == 0)
            $display("SUCCESS: Hardware matched MATLAB bit-for-bit!");
        else
            $display("FAIL: %0d mismatches, first at sample %0d", errors, first_bad);
        $finish;
    end
endmodule
