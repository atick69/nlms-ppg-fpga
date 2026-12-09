%% gen_vectors_stress2.m
% Directed two-channel stress vectors for BOTH cores (shift-NLMS and sign-sign), for tb/tb_stress2.v.
% Covers: p==0 with nonzero error, error clamp at +127 and -128, weight saturation at +WMAX (ch0) and
% -WMIN (ch1), e==0 with x~=0, x==0 with e~=0, full-scale spikes, ordinary rounding, wclip_cnt (cumulative per segment).
% No toolbox, no dataset needed. Pure double arithmetic (exact, all values << 2^53). Runs in MATLAB or Octave.
% Output: <repo>/test_vectors_stress2/ (shared inputs), test_vectors_stress2/shift/, test_vectors_stress2/sign/
function gen_vectors_stress2()
L = 32; M = 3*L; Fw = 16; Ww = Fw+3; sh0 = 9; MEXP = 15;
wmax = 2^(Ww-1)-1; wmin = -2^(Ww-1);

% ---- stimulus (deterministic: Park-Miller LCG, identical in MATLAB/Octave) ----
N1 = 150; N2 = 400; N = N1 + N2;
d = zeros(N,2); X = zeros(N,3);
s = 12345;                                  
% segment 1: n=1..40 -> X=0, d=(100,-100);  n=41..150 -> X=(127,127,-127), d=0
d(1:40,1) = 100; d(1:40,2) = -100;
X(41:N1,:) = repmat([127 127 -127], N1-40, 1);
% segment 2: random-ish data, first 5 samples have d=0 (zero weights -> e==0 with x~=0)
for n = 1:N2
    r = zeros(1,5);
    for k = 1:5, s = mod(s*16807, 2147483647); r(k) = s/2147483647 - 0.5; end
    t = n-1;
    for a = 1:3
        X(N1+n,a) = round(70*sin(2*pi*t/37 + 1.1*a) + 50*r(a));
    end
    for c = 1:2
        d(N1+n,c) = round(35*sin(2*pi*t/80 + c) + 0.5*X(N1+n,1) + 0.3*X(N1+n,2) + 20*r(3+c));
    end
end
d(N1+1:N1+5,:) = 0;
X(N1+100,:) = [127 127 127];  d(N1+100,:) = [127 -128];       % full-scale spike
X(N1+150,:) = [-128 -128 -128];
X = min(127, max(-128, X)); d = min(127, max(-128, d));
segstart = [1 N1+1];                                          % 1-based sample index of each segment start
nseg = numel(segstart);
w0seg = zeros(2*M, nseg);
w0seg(1:M,1)     = wmax;                                      % seg1: ch0 at +max, ch1 at min
w0seg(M+1:2*M,1) = wmin;                                      % seg2: both channels zero

repo = fileparts(fileparts(mfilename('fullpath')));   % repository root (this file lives in <repo>/matlab)
outroot = fullfile(repo, 'test_vectors_stress2');   % read by tb/tb_stress2.v (run from the repo root)
if ~exist(outroot,'dir'), mkdir(outroot); end
wr([outroot '/d_s2.txt'], d); wr([outroot '/X_s2.txt'], X);
wr([outroot '/seg_s2.txt'], segstart-1);                      % 0-based for the testbench
wr([outroot '/w0_s2.txt'], w0seg');                           % nseg rows of 2M values (ch0 taps, ch1 taps)

variants = {'shift','sign'};
for v = 1:2
    R = dump_core(variants{v}, d, X, segstart, w0seg, L, Fw, sh0, MEXP);
    dirv = [outroot '/' variants{v}]; if ~exist(dirv,'dir'), mkdir(dirv); end
    wr([dirv '/e_s2.txt'], R.e);  wr([dirv '/y_s2.txt'], R.y);
    wr([dirv '/p_s2.txt'], R.p);  wr([dirv '/sh_s2.txt'], R.sh);
    wr([dirv '/w_s2_ch1.txt'], R.W(:,:,1)); wr([dirv '/w_s2_ch2.txt'], R.W(:,:,2));
    wr([dirv '/wclip_s2.txt'], R.wclip_cum);
    fprintf('%-5s: cumulative wclip per segment = %s | e clamps: +127 x%d, -128 x%d | p==0 samples %d\n', ...
        variants{v}, mat2str(R.wclip_cum), sum(R.e(:)==127), sum(R.e(:)==-128), sum(R.p(:,1)==0));
end
fprintf('Vectors saved to %s/ (N=%d, %d segments)\n', outroot, N, nseg);
end

%% ---------------- local functions ----------------
function R = dump_core(variant, d, X, segstart, w0seg, L, Fw, sh0, MEXP)
    % Same arithmetic as nlms_fx (shift / sign_sign), B=8, but dumps y, p, sh, end-of-segment weights and
    % cumulative weight-clip events; weights are reloaded from w0seg at each segment start (buffer persists).
    N = size(d,1); M = 3*L; Ww = Fw+3;
    wmax = 2^(Ww-1)-1; wmin = -2^(Ww-1); half = 2^(Fw-1); sc = 2^Fw; stp = 2^(Fw-MEXP);
    nseg = numel(segstart);
    e = zeros(N,2); y = zeros(N,2); p = zeros(N,2); sh = zeros(N,2);
    W = zeros(M,2); Bm = zeros(L,3); Wend = zeros(M,nseg,2); wclip_cum = zeros(1,nseg); wc = 0; k = 0;
    for n = 1:N
        if k < nseg && n == segstart(k+1)
            k = k + 1; W = reshape(w0seg(:,k), M, 2);
        end
        Bm = [X(n,:); Bm(1:L-1,:)];
        buf = Bm(:);                                         % layout: axis*L + tap
        yy = floor((sum(W .* buf, 1) + half) / sc);
        en = min(127, max(-128, d(n,:) - yy));
        e(n,:) = en; y(n,:) = yy;
        switch variant
            case 'shift'
                pw = sum(buf.^2);
                if pw > 0, s_ = max(0, floor(log2(pw)) - sh0); else, s_ = 15; end
                p(n,:) = pw; sh(n,:) = s_;
                upd = buf .* en;
                if s_ > 0, upd = floor((upd + 2^(s_-1)) / 2^s_); end
            case 'sign'
                upd = sign(buf) .* sign(en) * stp;
        end
        Wn = W + upd;
        wc = wc + sum(any(Wn > wmax | Wn < wmin, 1));
        W = min(wmax, max(wmin, Wn));
        if (k < nseg && n+1 == segstart(k+1)) || n == N
            Wend(:,k,:) = reshape(W, M, 1, 2); wclip_cum(k) = wc;
        end
    end
    R.e = e; R.y = y; R.p = p; R.sh = sh; R.W = Wend; R.wclip_cum = wclip_cum;
end

function wr(name, A)      % integer matrix -> comma separated text (works in MATLAB and Octave)
    fid = fopen(name, 'w');
    for i = 1:size(A,1)
        fprintf(fid, '%d', A(i,1));
        for j = 2:size(A,2), fprintf(fid, ',%d', A(i,j)); end
        fprintf(fid, '\n');
    end
    fclose(fid);
end
