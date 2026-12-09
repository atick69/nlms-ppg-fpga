%% MATLAB_FINAL_MASTER.m
clear; clc; close all;
repo = fileparts(fileparts(mfilename('fullpath')));   % repository root (this file lives in <repo>/matlab)
root = fullfile(repo, 'dataset');   % <-- EDIT: folder with the IEEE SPC 2015 .mat files (searched recursively)
vecdir = fullfile(repo, 'test_vectors');   % read by tb/tb_nlms_shift_core.v (run from the repo root)
fs = 125; win = 8*fs; shift = 2*fs; nfft = 2^13;
lam = 0.04; mu = 0.01; L = 32; Fx = 6; Fw = 16;

SMOKE_TEST = false; 

[z,p,k] = butter(3, [0.4 4]/(fs/2), 'bandpass');
sos = zp2sos(z, p, k);

%% 1. Load Data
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

%% 2. Global Scaling
p_ppg = pctl([D.ppg], 99.9);
p_acc = pctl([D.acc], 99.9);
scale_ppg = 0.8 / p_ppg;
scale_acc = 0.8 / p_acc;

fprintf('\n--- HARDWARE CONSTANTS ---\n');
fprintf('PPG_ADC_SCALE = %.6f\n', scale_ppg);
fprintf('ACC_ADC_SCALE = %.6f\n', scale_acc);
fprintf('--------------------------\n');

%% 3. Hardware Evaluation
if SMOKE_TEST, Ls = 32; else, Ls = [32, 16]; end
fprintf('\n--- Evaluating Hardware Model ---\n');
aae_matrix = zeros(length(Ls), nS);
total_wclips = zeros(1, length(Ls));
total_pclamps = zeros(1, length(Ls));
total_samples = zeros(1, length(Ls));
min_rms_ppg = inf; min_rms_acc = inf;

for c = 1:length(Ls)
    L_curr = Ls(c);
    for i = 1:nS
        d_int = int64(max(-128, min(127, round(D(i).ppg * scale_ppg * 2^Fx)')));
        X_int = int64(max(-128, min(127, round(D(i).acc * scale_acc * 2^Fx)')));
        
        min_rms_ppg = min(min_rms_ppg, rms(double(d_int(:))));
        min_rms_acc = min(min_rms_acc, rms(double(X_int(:))));
        
        [e_int, ~, ~, ~, ~, p_clamps, wclips] = nlms_int_core(d_int, X_int, L_curr, Fx, Fw, mu, false);
        total_wclips(c) = total_wclips(c) + wclips;
        total_pclamps(c) = total_pclamps(c) + p_clamps;
        total_samples(c) = total_samples(c) + (size(d_int,1) * size(d_int,2));
        
        e_float = double(e_int') / 2^Fx;
        e_float(:, 1:100) = 0; 
        
        h = viterbi_track_acc(e_float, D(i).acc, fs, win, shift, nfft, numel(D(i).ref), lam);
        aae_matrix(c, i) = mean(abs(h - D(i).ref));
    end
    pct = (total_pclamps(c) / total_samples(c)) * 100;
    fprintf('L=%d: Mean %.2f | Med %.2f | W-Clips: %d | p<512 Clamps: %.1f%%\n', ...
        L_curr, mean(aae_matrix(c,:)), median(aae_matrix(c,:)), total_wclips(c), pct);
end
fprintf('Worst-case RMS across files: PPG %.2f LSB | ACC %.2f LSB\n', min_rms_ppg, min_rms_acc);

if ~exist(fullfile(repo,'results'),'dir'), mkdir(fullfile(repo,'results')); end
save(fullfile(repo,'results','results.mat'),'aae_matrix','scale_ppg','scale_acc');   % not read by any other script

%% 4. LOSO
subj_id = cell(1, nS);
for i = 1:nS
    tok = regexp(D(i).name, '(DATA_S?\d+|TEST_S\d+)', 'match', 'once');
    subj_id{i} = tok;
end
subjects = unique(subj_id);
loso_aae = zeros(1, nS);
for s = 1:numel(subjects)
    test_sub = subjects{s};
    test_idx = find(strcmp(subj_id, test_sub));
    train_idx = find(~strcmp(subj_id, test_sub));
    if isempty(train_idx), continue; end
    train_means = mean(aae_matrix(:, train_idx), 2);
    [~, best_c] = min(train_means);
    for k = 1:numel(test_idx)
        loso_aae(test_idx(k)) = aae_matrix(best_c, test_idx(k));
    end
end

fprintf('\n--- FINAL RESULTS ---\n');
fprintf('Pooled L=32 Mean: %.2f bpm\n', mean(aae_matrix(1,:)));
fprintf('LOSO Mean: %.2f | Med: %.2f bpm\n', mean(loso_aae), median(loso_aae));

%% 5. GENERATE GOLDEN VECTORS
fprintf('\nGenerating Test Vectors...\n');
if ~exist(vecdir, 'dir'), mkdir(vecdir); end

idx_01 = find(contains({D.name}, 'DATA_01'), 1);
d_int = int64(max(-128, min(127, round(D(idx_01).ppg * scale_ppg * 2^Fx)')));
X_int = int64(max(-128, min(127, round(D(idx_01).acc * scale_acc * 2^Fx)')));
[e_int, y_q, p_arr, sh_arr, w_snapshots, ~, ~] = nlms_int_core(d_int, X_int, L, Fx, Fw, mu, true);

writematrix(d_int, fullfile(vecdir, 'd_int.txt'));
writematrix(X_int, fullfile(vecdir, 'X_int.txt'));
writematrix(e_int, fullfile(vecdir, 'e_int_expected.txt'));
writematrix(y_q, fullfile(vecdir, 'y_quant.txt'));
writematrix(p_arr, fullfile(vecdir, 'p_val.txt'));
writematrix(sh_arr, fullfile(vecdir, 'shift_amount.txt'));

writematrix(w_snapshots(:,:,1), fullfile(vecdir, 'weight_snapshots_ch1.txt'));
writematrix(w_snapshots(:,:,2), fullfile(vecdir, 'weight_snapshots_ch2.txt'));

% Synthetic Stress Test
d_stress = int64([zeros(100,1); repmat(127,200,1)]);
X_stress = int64([zeros(100,3); repmat([127 -127 0], 200, 1)]);
w0_stress = int64(repmat(2^(Fw+3-1)-1, 3*L, 1)); 
[e_stress, y_q_s, ~, ~, w_s, p_c_s, w_c_s] = nlms_int_core(d_stress, X_stress, L, Fx, Fw, mu, true, w0_stress);

if w_c_s == 0, fprintf('WARNING: Stress test did not force weight clipping!\n'); 
else, fprintf('SUCCESS: Stress test triggered %d weight clips.\n', w_c_s); end

writematrix(d_stress, fullfile(vecdir, 'd_stress.txt'));
writematrix(X_stress, fullfile(vecdir, 'X_stress.txt'));
writematrix(e_stress, fullfile(vecdir, 'e_stress_expected.txt'));
writematrix(y_q_s, fullfile(vecdir, 'y_stress.txt'));
writematrix(w0_stress, fullfile(vecdir, 'w0_stress.txt'));
writematrix(w_s(:,:,1), fullfile(vecdir, 'w_stress_snapshots.txt'));

fprintf('Vectors saved to %s\n', vecdir);

%% ---------------- Functions ----------------
function [e_int, y_quant_out, p_arr, sh_arr, w_snapshots, p_clamps, wclips] = nlms_int_core(d_int, X_int, L, Fx, Fw, mu, dump_debug, w0)
    N = size(d_int, 1); C = size(d_int, 2); M = 3*L;
    if nargin < 8, w0 = []; end
    if nargin < 7, dump_debug = false; end
    
    e_int = zeros(N, C, 'int64');
    if dump_debug
        y_quant_out = zeros(N, C, 'int64');
        p_arr = zeros(N, C, 'int64');
        sh_arr = zeros(N, C, 'int64');
        % FIX 1: Add an extra column for the final snapshot
        nSnap = floor(N/1000) + 2;
        w_snapshots = zeros(M, nSnap, C, 'int64'); 
    else
        y_quant_out = []; p_arr = []; sh_arr = []; w_snapshots = [];
    end
    
    w_max = int64(2^(Fw+3-1) - 1); w_min = int64(-2^(Fw+3-1));
    p_clamps = 0; wclips = 0;
    sh0 = round(log2(mu * 2^Fw)); 
    
    for ch = 1:C
        if isempty(w0)
            w = zeros(M, 1, 'int64'); 
        else
            w = w0;
        end
        buf = zeros(M, 1, 'int64');
        if dump_debug, w_snapshots(:, 1, ch) = w; end
        
        for n = 1:N
            for a = 1:3
                i = (a-1)*L + (1:L);
                buf(i) = [X_int(n,a); buf(i(1:end-1))];
            end
            y_acc = sum(w .* buf);
            y_quant = idivide(y_acc + int64(2^(Fw-1)), int64(2^Fw), 'floor');
            en = d_int(n,ch) - y_quant;
            en = max(int64(-128), min(int64(127), en)); 
            e_int(n,ch) = en;
            if dump_debug, y_quant_out(n, ch) = y_quant; end
            
            p = sum(buf .^ 2);
            if p > 0 && p < 512, p_clamps = p_clamps + 1; end
            if p > 0
                highest_bit = floor(log2(double(p)));
                sh = highest_bit - sh0; 
            else
                sh = 15;
            end
            sh = max(0, sh); 
            if dump_debug, p_arr(n, ch) = p; sh_arr(n, ch) = sh; end
            
            upd = en .* buf;
            if sh > 0
                upd_shifted = idivide(upd + bitshift(int64(1), sh-1), bitshift(int64(1), sh), 'floor');
            else
                upd_shifted = upd;
            end
            
            w_next = w + upd_shifted;
            if any(w_next > w_max | w_next < w_min), wclips = wclips + 1; end
            w = max(w_min, min(w_max, w_next));
            
            if dump_debug && mod(n, 1000) == 0
                w_snapshots(:, floor(n/1000) + 1, ch) = w;
            end
        end
        % FIX 2: Save the final weights after the loop ends
        if dump_debug, w_snapshots(:, end, ch) = w; end
    end
end

function v = pctl(x, p)
    x = sort(abs(x(:))); v = x(max(1, round(p/100*numel(x))));
end

function hr = viterbi_track_acc(ppg, acc, fs, win, shift, nfft, nW, lam)
    f = (0:nfft/2-1)*fs/nfft*60;
    sel = find(f>=45 & f<=190); fb = f(sel); K = numel(sel);
    hw = hann(win)'; S = zeros(nW,K);
    for w = 1:nW
        idx = (w-1)*shift + (1:win);
        if idx(end) > size(ppg,2)
            if w > 1, S(w:end,:) = repmat(S(w-1,:), nW-w+1, 1); end
            break;
        end
        P = zeros(1,nfft/2);
        for ch = 1:size(ppg,1)
            X = abs(fft(ppg(ch,idx).*hw, nfft)); P = P + X(1:nfft/2);
        end
        P_acc = zeros(1,nfft/2);
        for ax = 1:size(acc,1)
            Xa = abs(fft(acc(ax,idx).*hw, nfft)); P_acc = P_acc + Xa(1:nfft/2);
        end
        P_acc_band = P_acc; P_acc_band(f<45 | f>190) = 0;
        [~, max_idx] = max(P_acc_band);
        notch_halfwidth = 5; peak_bins = [max_idx, 2*max_idx];
        for pb = peak_bins
            if pb <= nfft/2
                start_bin = max(1, pb - notch_halfwidth);
                end_bin = min(nfft/2, pb + notch_halfwidth);
                P(start_bin:end_bin) = P(start_bin:end_bin) * 0.1; 
            end
        end
        p = P(sel); 
        if max(p) > 0, S(w,:) = p/max(p); end 
    end
    step = 3; S = S(:,1:step:end); fb = fb(1:step:end); K = numel(fb);
    C = log(S+1e-3); D = abs(fb(:)-fb(:)');
    V = C(1,:); bp = zeros(nW,K);
    for w = 2:nW
        [m,ix] = max(V(:) - lam*D, [], 1);
        bp(w,:) = ix; V = C(w,:) + m;
    end
    [~,k] = max(V); path = zeros(nW,1); path(nW) = k; 
    for w = nW:-1:2, path(w-1) = bp(w,path(w)); end
    hr = fb(path)';
end
