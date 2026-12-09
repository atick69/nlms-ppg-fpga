%% stageA_fixedpoint_sweep.m
% Stage A: fixed-point stacked NLMS (no toolbox), switchable variants,
% word-length sweep, and NESTED leave-one-subject-out (mu and lam are tuned
% on training subjects only, inside every fold).
%
% Variants:  'float'       float NLMS, same sosfilt front end (reference)
%            'nlms_shift'  divider-free NLMS (rtl/nlms_shift_core.v)
%            'sign_error'  w += mu*sign(e)*x
%            'sign_sign'   w += mu*sign(e)*sign(x)
%
% Word lengths: data = B bits, Q2.(B-2); weights Fw = min(B+8,24) frac bits,
% width Fw+3 (B=8 -> Q3.16, 19 bit = rtl/nlms_shift_core.v). All arithmetic is done in
% double, which is EXACT while every intermediate stays below 2^53; this is
% asserted inside nlms_fx.
%
% FIRST run with SMOKE_TEST = true, then set it to false for the full sweep.
% Notes: (1) the global scale constants use the 99.9th percentile of ALL files (no labels, but the held-out
% subject is included; refitting per fold would need 20x the runtime and was not done). (2) mu/lam grids were widened
% after looking at an earlier run (documented in the README / CHANGELOG); freeze them before any further run.
clear; clc; close all;

%% ---- settings ----
repo = fileparts(fileparts(mfilename('fullpath')));   % repository root (this file lives in <repo>/matlab)
root       = fullfile(repo, 'dataset');   % <-- EDIT: folder with the IEEE SPC 2015 .mat files (searched recursively)
resdir     = fullfile(repo, 'results');   % outputs: stageA_results.csv/.mat, stageA_paired.csv
if ~exist(resdir, 'dir'), mkdir(resdir); end
SMOKE_TEST = false;
ZERO_HEAD  = 100;                         % same as MATLAB_FINAL_MASTER (hides start-up transient)
fs = 125; win = 8*fs; shift = 2*fs; nfft = 2^13;

lam_grid = [0.04 0.08 0.16 0.32 0.64];    % 0.04 added: 0.08 was at the grid edge (grid widened after seeing results; say so in paper)
mu_grid.float      = [0.0025 0.005 0.01 0.02 0.04];
mu_grid.nlms_shift = [0.0025 0.005 0.01 0.02 0.04];   % mapped to sh0 = round(log2(mu*2^Fw)) -> power of 2
mu_grid.sign_error = 2.^[-10 -11 -12 -13 -14];        % v1 picked the smallest step (edge)
mu_grid.sign_sign  = 2.^[-12 -13 -14 -15 -16];        % m <= Fw=16 at B=8

% designs: variant, taps per axis L, data bits B
dz = {'float', 32, NaN};
for B = [6 8 10 12 14 16 20], dz(end+1,:) = {'nlms_shift', 32, B}; end
for L = [16 64],              dz(end+1,:) = {'nlms_shift', L, 8};  end
dz(end+1,:) = {'sign_error', 32, 8};
dz(end+1,:) = {'sign_sign',  32, 8};
if SMOKE_TEST, dz = dz([1 3 end], :); lam_grid = lam_grid(1); end
nD = size(dz, 1);

%% ---- 1. load data (same as MATLAB_FINAL_MASTER) ----
[z,p,k] = butter(3, [0.4 4]/(fs/2), 'bandpass');
sos = zp2sos(z, p, k);
fprintf('Loading data...\n');
D = struct('ppg',{},'acc',{},'ref',{},'name',{});
f_data = dir(fullfile(root, '**', 'DATA_*.mat'));
f_test = dir(fullfile(root, '**', 'TEST_*.mat'));
all_files = [f_data; f_test];
all_files = all_files(~contains({all_files.name}, 'BPMtrace', 'IgnoreCase', true));
idx = 1;
for i = 1:numel(all_files)
    base = erase(all_files(i).name, '.mat');
    S = load(fullfile(all_files(i).folder, all_files(i).name));
    if ~isfield(S, 'sig'), continue; end
    sig = S.sig;
    rf = dir(fullfile(root, '**', [base '_BPMtrace.mat']));
    if isempty(rf) && startsWith(base, 'TEST_'), rf = dir(fullfile(root, '**', [strrep(base, 'TEST', 'True') '.mat'])); end
    if isempty(rf), continue; end
    R = load(fullfile(rf(1).folder, rf(1).name));
    D(idx).name = base; D(idx).ref = R.BPM0(:);
    if size(sig, 1) >= 6
        D(idx).ppg = sosfilt(sos, sig(2:3,:)')';
        D(idx).acc = sosfilt(sos, sig(4:6,:)')';
    else
        D(idx).ppg = sosfilt(sos, sig(1:2,:)')';
        D(idx).acc = sosfilt(sos, sig(3:5,:)')';
    end
    idx = idx + 1;
    if SMOKE_TEST && idx > 2, break; end
end
nS = numel(D);
fprintf('Loaded %d files.\n', nS);

%% ---- 2. global scaling (hardware constants) + per-file precompute ----
scale_ppg = 0.8 / pctl([D.ppg], 99.9);
scale_acc = 0.8 / pctl([D.acc], 99.9);
for i = 1:nS
    D(i).dS = D(i).ppg' * scale_ppg;                  % N x 2, scaled float
    D(i).XS = D(i).acc' * scale_acc;                  % N x 3
    D(i).pk = acc_peak_bins(D(i).acc, fs, win, shift, nfft, numel(D(i).ref));
end
subj = cell(1, nS); isTest = false(1, nS);
for i = 1:nS
    t = regexp(D(i).name, '(DATA_S?\d+|TEST_S\d+)', 'match', 'once');
    if isempty(t), t = D(i).name; end
    subj{i} = t; isTest(i) = startsWith(D(i).name, 'TEST');
end
subjects = unique(subj);
fprintf('%d files, %d subjects (LOSO folds).\n', nS, numel(subjects));

%% ---- 3. self-test: nlms_fx must equal the verified int64 core bit-for-bit ----
n0 = min(4000, size(D(1).dS, 1));
[e_new, ~] = nlms_fx('nlms_shift', D(1).dS(1:n0,:), D(1).XS(1:n0,:), 32, 8, 0.01);
d_i = int64(max(-128, min(127, round(D(1).dS(1:n0,:) * 2^6))));
X_i = int64(max(-128, min(127, round(D(1).XS(1:n0,:) * 2^6))));
e_old = nlms_int_core_ref(d_i, X_i, 32, 6, 16, 0.01);
assert(isequal(double(e_old), e_new), 'SELF-TEST FAILED: nlms_fx differs from nlms_int_core');
fprintf('Self-test passed: nlms_fx == nlms_int_core (first %d samples).\n\n', n0);

%% ---- 4. sweep ----
res = struct('name',{},'pool_mean',{},'pool_med',{},'loso_mean',{},'loso_med',{}, ...
             'loso_data',{},'loso_test',{},'wclips',{},'wabs',{},'wbits',{},'pick_mu',{},'pick_lam',{});
A_all = cell(1,size(dz,1)); picks_all = cell(1,size(dz,1)); mus_all = cell(1,size(dz,1));
loso_all = zeros(nD, nS);
for d = 1:nD
    variant = dz{d,1}; L = dz{d,2}; B = dz{d,3};
    mus = mu_grid.(variant);
    if SMOKE_TEST, mus = mus(ceil(end/2)); end
    A  = zeros(numel(mus), numel(lam_grid), nS);
    WC = zeros(numel(mus), nS); WM = zeros(numel(mus), nS);
    tic;
    for im = 1:numel(mus)
        for i = 1:nS
            nW = numel(D(i).ref);
            [e, WC(im,i), WM(im,i)] = run_nlms(variant, D(i).dS, D(i).XS, L, B, mus(im));
            e(:, 1:ZERO_HEAD) = 0;
            [Sp, fb] = hr_spectrogram(e, D(i).pk, fs, win, shift, nfft, nW);
            for il = 1:numel(lam_grid)
                h = viterbi_path(Sp, fb, lam_grid(il), nW);
                A(im,il,i) = mean(abs(h(:) - D(i).ref(:)));
            end
        end
    end
    flat = reshape(A, numel(mus)*numel(lam_grid), nS);   % config x file
    % pooled (leaky): best config chosen on ALL files
    [~, bi_pool] = min(mean(flat, 2));
    pool = flat(bi_pool, :);
    % nested LOSO: config chosen on training subjects only
    loso = zeros(1, nS); picks = zeros(1, numel(subjects));
    for s = 1:numel(subjects)
        te = strcmp(subj, subjects{s}); tr = ~te;
        if ~any(tr), tr = te; end
        [~, bi] = min(mean(flat(:, tr), 2));
        loso(te) = flat(bi, te); picks(s) = bi;
    end
    loso_all(d, :) = loso;
    [im_p, ~] = ind2sub([numel(mus) numel(lam_grid)], bi_pool);
    [bi_mode, ~] = mode(picks);
    [im_m, il_m] = ind2sub([numel(mus) numel(lam_grid)], bi_mode);

    r.name = sprintf('%s L=%d B=%g', variant, L, B);
    r.pool_mean = mean(pool); r.pool_med = median(pool);
    r.loso_mean = mean(loso); r.loso_med = median(loso);
    r.loso_data = mean(loso(~isTest)); r.loso_test = mean(loso(isTest));
    r.wclips = sum(WC(im_p, :)); r.pick_mu = mus(im_m); r.pick_lam = lam_grid(il_m);   % most-picked over the folds
    A_all{d} = A; picks_all{d} = picks; mus_all{d} = mus;                                   % keep everything: per-file grid + per-fold picks
    r.wabs = max(WM(:)); r.wbits = ceil(log2(r.wabs + 1)) + 1;   % worst case over ALL mu and files; signed bits needed
    res(end+1) = r; %#ok<SAGROW>
    fprintf('[%d/%d] %-26s pooled(leaky) %.2f/%.2f | LOSO %.2f/%.2f (DATA %.2f, TEST %.2f) | wclips %d | max|w| %d (%d bits) | mu=%.4g lam=%.3g | %.0fs\n', ...
        d, nD, r.name, r.pool_mean, r.pool_med, r.loso_mean, r.loso_med, ...
        r.loso_data, r.loso_test, r.wclips, r.wabs, r.wbits, r.pick_mu, r.pick_lam, toc);
    if numel(mus) > 1 && (im_m == 1 || im_m == numel(mus))
        fprintf('      note: most-picked mu is at the edge of its grid -> widen mu_grid.%s\n', variant);
    end
    if numel(lam_grid) > 1 && (il_m == 1 || il_m == numel(lam_grid))
        fprintf('      note: most-picked lam is at the edge of lam_grid\n');
    end
end

%% ---- 5. save + table + plot ----
T = struct2table(res);
writetable(T, fullfile(resdir, 'stageA_results.csv'));
save(fullfile(resdir, 'stageA_results.mat'), 'res', 'loso_all', 'dz', 'scale_ppg', 'scale_acc', 'subj', 'A_all', 'picks_all', 'mus_all', 'lam_grid');
fprintf('\nSaved stageA_results.csv / .mat\n');

Lv = cell2mat(dz(:,2)); Bv = cell2mat(dz(:,3));
sel = strcmp(dz(:,1), 'nlms_shift') & Lv == 32;
if any(sel)
    [Bs, o] = sort(Bv(sel)); ym = [res(sel).loso_mean]; ym = ym(o);
    figure; plot(Bs, ym, 'o-', 'LineWidth', 1.5); hold on;
    plot([min(Bs) max(Bs)], [res(1).loso_mean res(1).loso_mean], 'k--');
    xlabel('data word length B (bits)'); ylabel('LOSO mean AAE (bpm)');
    legend('fixed-point NLMS (shift)', 'float NLMS', 'Location', 'best'); grid on;
    title('AAE vs word length (L=32)');
end

%% ---- 5b. paired comparison against the reference design (subject level) ----
% Positive difference = design is WORSE than the reference. Unit of analysis = subject (20 folds, not 22 files),
% 95% CI by bootstrap over subjects, p by random sign-flip test on subject means (20000 flips), Holm-corrected.
% No toolbox needed; uses a deterministic LCG so the numbers are reproducible.
ref_idx = find(strcmp(dz(:,1), 'nlms_shift') & cell2mat(dz(:,2)) == 32 & cell2mat(dz(:,3)) == 8, 1);
nSubj = numel(subjects);
if ~isempty(ref_idx) && nSubj >= 5
    subjmat = zeros(nD, nSubj);
    for si = 1:nSubj, subjmat(:, si) = mean(loso_all(:, strcmp(subj, subjects{si})), 2); end
    nB = 5000; nP = 20000;
    others = setdiff(1:nD, ref_idx);
    cmp = zeros(numel(others), 4);                       % mean diff, CI lo, CI hi, raw p
    for ii = 1:numel(others)
        dv = subjmat(others(ii), :) - subjmat(ref_idx, :);
        md = mean(dv);
        ub = lcg_uniform(nB*nSubj, 1000 + ii);
        bm = zeros(1, nB);
        for b = 1:nB
            ix = 1 + floor(ub((b-1)*nSubj + (1:nSubj)) * nSubj);
            bm(b) = mean(dv(ix));
        end
        bm = sort(bm);
        up = lcg_uniform(nP*nSubj, 5000 + ii);
        pm = zeros(1, nP);
        for q = 1:nP
            fl = 2*(up((q-1)*nSubj + (1:nSubj)) > 0.5) - 1;
            pm(q) = abs(mean(dv(:)' .* fl(:)'));
        end
        cmp(ii,:) = [md, bm(max(1, round(0.025*nB))), bm(min(nB, round(0.975*nB))), (1 + sum(pm >= abs(md) - 1e-12)) / (nP + 1)];
    end
    [ps, ord] = sort(cmp(:,4)); m_ = numel(ps);
    holm = zeros(m_,1); runmax = 0;
    for k_ = 1:m_, runmax = max(runmax, (m_-k_+1)*ps(k_)); holm(ord(k_)) = min(1, runmax); end
    fprintf('\nPaired comparison vs %s (subject level, n=%d), positive = worse than reference:\n', res(ref_idx).name, nSubj);
    fid = fopen(fullfile(resdir, 'stageA_paired.csv'), 'w'); fprintf(fid, 'design,mean_diff,ci_lo,ci_hi,p_raw,p_holm\n');
    for ii = 1:numel(others)
        fprintf('  %-26s diff %+6.2f  CI [%+6.2f, %+6.2f]  p=%.3f  Holm p=%.3f\n', res(others(ii)).name, cmp(ii,1), cmp(ii,2), cmp(ii,3), cmp(ii,4), holm(ii));
        fprintf(fid, '"%s",%.4f,%.4f,%.4f,%.4f,%.4f\n', res(others(ii)).name, cmp(ii,1), cmp(ii,2), cmp(ii,3), cmp(ii,4), holm(ii));
    end
    fclose(fid);
    save(fullfile(resdir, 'stageA_results.mat'), 'cmp', 'holm', 'others', 'ref_idx', 'subjmat', '-append');
end

%% ---- 6. quantisation-only metric (tracker-independent) ----
% SNR of e(B) against e(B=20), same algorithm, L=32, mu=0.01, first ZERO_HEAD samples skipped
Bq = [6 8 10 12 14 16]; qs = nan(numel(Bq), nS);
for i = 1:nS
    er = nlms_fx('nlms_shift', D(i).dS, D(i).XS, 32, 20, 0.01) / 2^18;
    a = ZERO_HEAD+1 : size(er,1);
    for b = 1:numel(Bq)
        eb = nlms_fx('nlms_shift', D(i).dS, D(i).XS, 32, Bq(b), 0.01) / 2^(Bq(b)-2);
        qs(b,i) = 10*log10(sum(sum(er(a,:).^2)) / max(sum(sum((eb(a,:)-er(a,:)).^2)), eps));
    end
end
fprintf('\nQuantisation SNR vs B=20 (dB):\n');
for b = 1:numel(Bq)
    fprintf('  B=%2d  median %5.1f  min %5.1f\n', Bq(b), median(qs(b,:)), min(qs(b,:)));
end
save(fullfile(resdir, 'stageA_results.mat'), 'res', 'loso_all', 'dz', 'scale_ppg', 'scale_acc', 'subj', 'Bq', 'qs');

%% ================= functions =================
function u = lcg_uniform(n, seed)      % Park-Miller minimal-standard LCG, exact in double precision
    u = zeros(1, n); st = mod(seed, 2147483646) + 1;
    for i = 1:n, st = mod(st * 16807, 2147483647); u(i) = st / 2147483647; end
end

function [e, wc, wm] = run_nlms(variant, dS, XS, L, B, mu)
    if strcmp(variant, 'float')
        e = nlms_float(dS, XS, L, mu, 0.03)'; wc = 0; wm = 0;   % eps_reg=0.03: best of {1e-3,0.01,0.03,0.1,0.3,1}, chosen on all files (small leak, float baseline only)
    else
        [ei, wc, wm] = nlms_fx(variant, dS, XS, L, B, mu);
        e = ei' / 2^(B-2);
    end
end

function e = nlms_float(dS, XS, L, mu, eps_reg)
    N = size(dS,1); M = 3*L; e = zeros(N,2);
    W = zeros(M,2); Bm = zeros(L,3);
    for n = 1:N
        Bm = [XS(n,:); Bm(1:L-1,:)];
        buf = Bm(:);                              % layout: axis*L + tap (as in RTL)
        en = dS(n,:) - sum(W .* buf, 1);
        e(n,:) = en;
        W = W + mu * (buf .* en) / (sum(buf.^2) + eps_reg);
    end
end

function [e, wclips, wabs] = nlms_fx(variant, dS, XS, L, B, mu)
    Fx = B-2; Fw = min(B+8, 24); Ww = Fw+3; M = 3*L;
    assert(Ww + B + ceil(log2(M)) - 2 <= 53, 'word length too large for exact double arithmetic');
    qmax = 2^(B-1)-1; qmin = -2^(B-1);
    d = min(qmax, max(qmin, round(dS * 2^Fx)));
    X = min(qmax, max(qmin, round(XS * 2^Fx)));
    wmax = 2^(Ww-1)-1; wmin = -2^(Ww-1);
    half = 2^(Fw-1); sc = 2^Fw;
    switch variant
        case 'nlms_shift'
            sh0 = round(log2(mu * sc));
        case 'sign_error'
            m = round(-log2(mu)); q = Fw - Fx - m;
        case 'sign_sign'
            m = round(-log2(mu)); assert(Fw - m >= 0, 'sign_sign step too small for Fw');
            stp = 2^(Fw - m);
        otherwise
            error('unknown variant %s', variant);
    end
    N = size(d,1); e = zeros(N,2); wclips = 0; wabs = 0;
    W = zeros(M,2); Bm = zeros(L,3);
    for n = 1:N
        Bm = [X(n,:); Bm(1:L-1,:)];
        buf = Bm(:);
        y  = floor((sum(W .* buf, 1) + half) / sc);
        en = min(qmax, max(qmin, d(n,:) - y));
        e(n,:) = en;
        switch variant
            case 'nlms_shift'
                pw = sum(buf.^2);
                if pw > 0, sh = max(0, floor(log2(pw)) - sh0); else, sh = 15; end
                upd = buf .* en;
                if sh > 0, upd = floor((upd + 2^(sh-1)) / 2^sh); end
            case 'sign_error'
                upd = buf .* sign(en);
                if q >= 0, upd = upd * 2^q; else, upd = floor((upd + 2^(-q-1)) / 2^(-q)); end
            case 'sign_sign'
                upd = sign(buf) .* sign(en) * stp;
        end
        Wn = W + upd;
        wclips = wclips + sum(any(Wn > wmax | Wn < wmin, 1));
        W = min(wmax, max(wmin, Wn));
        wabs = max(wabs, max(abs(W(:))));
    end
end

% verified int64 reference (MATLAB_FINAL_MASTER nlms_int_core, debug outputs removed)
function e_int = nlms_int_core_ref(d_int, X_int, L, Fx, Fw, mu) %#ok<INUSL>
    N = size(d_int,1); C = size(d_int,2); M = 3*L;
    e_int = zeros(N, C, 'int64');
    w_max = int64(2^(Fw+3-1) - 1); w_min = int64(-2^(Fw+3-1));
    sh0 = round(log2(mu * 2^Fw));
    for ch = 1:C
        w = zeros(M,1,'int64'); buf = zeros(M,1,'int64');
        for n = 1:N
            for a = 1:3
                i = (a-1)*L + (1:L);
                buf(i) = [X_int(n,a); buf(i(1:end-1))];
            end
            y_acc = sum(w .* buf);
            y_quant = idivide(y_acc + int64(2^(Fw-1)), int64(2^Fw), 'floor');
            en = max(int64(-128), min(int64(127), d_int(n,ch) - y_quant));
            e_int(n,ch) = en;
            p = sum(buf .^ 2);
            if p > 0, sh = floor(log2(double(p))) - sh0; else, sh = 15; end
            sh = max(0, sh);
            upd = en .* buf;
            if sh > 0, upd = idivide(upd + bitshift(int64(1), sh-1), bitshift(int64(1), sh), 'floor'); end
            w = max(w_min, min(w_max, w + upd));
        end
    end
end

function v = pctl(x, p)
    x = sort(abs(x(:))); v = x(max(1, round(p/100*numel(x))));
end

% dominant ACC bin per window (independent of the NLMS output -> computed once per file)
function pk = acc_peak_bins(acc, fs, win, shift, nfft, nW)
    f = (0:nfft/2-1)*fs/nfft*60; hw = hann(win)'; pk = zeros(nW,1);
    for w = 1:nW
        idx = (w-1)*shift + (1:win);
        if idx(end) > size(acc,2), break; end
        P_acc = zeros(1, nfft/2);
        for ax = 1:size(acc,1)
            Xa = abs(fft(acc(ax,idx).*hw, nfft)); P_acc = P_acc + Xa(1:nfft/2);
        end
        P_acc(f<45 | f>190) = 0;
        [~, pk(w)] = max(P_acc);
    end
end

% normalised spectrogram (nW x K) of the cleaned PPG with ACC-peak suppression
function [S, fb] = hr_spectrogram(ppg, pk, fs, win, shift, nfft, nW)
    f = (0:nfft/2-1)*fs/nfft*60;
    sel = find(f>=45 & f<=190); fb = f(sel); K = numel(sel);
    hw = hann(win)'; S = zeros(nW,K);
    for w = 1:nW
        idx = (w-1)*shift + (1:win);
        if idx(end) > size(ppg,2)
            if w > 1, S(w:end,:) = repmat(S(w-1,:), nW-w+1, 1); end
            break;
        end
        P = zeros(1, nfft/2);
        for ch = 1:size(ppg,1)
            X = abs(fft(ppg(ch,idx).*hw, nfft)); P = P + X(1:nfft/2);
        end
        for pb = [pk(w), 2*pk(w)]
            if pb <= nfft/2
                s0 = max(1, pb-5); e0 = min(nfft/2, pb+5);
                P(s0:e0) = P(s0:e0) * 0.1;
            end
        end
        pp = P(sel);
        if max(pp) > 0, S(w,:) = pp/max(pp); end
    end
    S = S(:,1:3:end); fb = fb(1:3:end);
end

function hr = viterbi_path(S, fb, lam, nW)
    K = numel(fb);
    C = log(S + 1e-3); Dm = abs(fb(:) - fb(:)');
    V = C(1,:); bp = zeros(nW,K); lD = lam * Dm;
    for w = 2:nW
        [m, ix] = max(V(:) - lD, [], 1);
        bp(w,:) = ix; V = C(w,:) + m;
    end
    [~, kk] = max(V); pth = zeros(nW,1); pth(nW) = kk;
    for w = nW:-1:2, pth(w-1) = bp(w, pth(w)); end
    hr = fb(pth)';
end
