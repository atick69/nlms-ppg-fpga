%% gen_vectors_sign_sign.m
% Golden vectors for nlms_sign_core.v (sign-sign LMS, B=8, L=32, step 2^-15).
% Needs results/stageA_results.mat (scale constants; written by stageA_fixedpoint_sweep.m, also shipped in the repo)
% and the IEEE SPC 2015 dataset (see 'root' below). Writes <repo>/test_vectors_sign/ (read by tb/tb_nlms_sign_core.v,
% which must be run from the repo root).
clear; clc;
repo = fileparts(fileparts(mfilename('fullpath')));   % repository root (this file lives in <repo>/matlab)
root = fullfile(repo, 'dataset');   % <-- EDIT: folder with the IEEE SPC 2015 .mat files (searched recursively)
vecdir = fullfile(repo, 'test_vectors_sign');
fs = 125; L = 32; B = 8; Fx = B-2; Fw = 16; MEXP = 15;
Sc = load(fullfile(repo, 'results', 'stageA_results.mat'), 'scale_ppg', 'scale_acc');
[z,p,k] = butter(3, [0.4 4]/(fs/2), 'bandpass'); sos = zp2sos(z, p, k);

f = dir(fullfile(root, '**', 'DATA_01*.mat'));
f = f(~contains({f.name}, 'BPMtrace', 'IgnoreCase', true));
S = load(fullfile(f(1).folder, f(1).name)); sig = S.sig;
if size(sig,1) >= 6
    ppg = sosfilt(sos, sig(2:3,:)')'; acc = sosfilt(sos, sig(4:6,:)')';
else
    ppg = sosfilt(sos, sig(1:2,:)')'; acc = sosfilt(sos, sig(3:5,:)')';
end
q = @(v) min(127, max(-128, round(v * 2^Fx)));
d_int = q(ppg' * Sc.scale_ppg);        % N x 2
X_int = q(acc' * Sc.scale_acc);        % N x 3

if ~exist(vecdir, 'dir'), mkdir(vecdir); end
[e, yq, W1, W2] = sign_sign_dump(d_int, X_int, L, Fw, MEXP, []);
writematrix(d_int, fullfile(vecdir, 'd_int.txt'));
writematrix(X_int, fullfile(vecdir, 'X_int.txt'));
writematrix(e,     fullfile(vecdir, 'e_int_expected.txt'));
writematrix(yq,    fullfile(vecdir, 'y_quant.txt'));
writematrix(W1,    fullfile(vecdir, 'weight_snapshots_ch1.txt'));
writematrix(W2,    fullfile(vecdir, 'weight_snapshots_ch2.txt'));

% stress: weights preloaded at max, full-scale inputs -> saturation
d_s = [zeros(100,1); repmat(127,200,1)];
X_s = [zeros(100,3); repmat([127 -127 0], 200, 1)];
w0  = repmat(2^(Fw+3-1)-1, 3*L, 1);
[e_s, y_s, Ws, ~, wc] = sign_sign_dump([d_s zeros(300,1)], X_s, L, Fw, MEXP, w0);
if wc == 0, fprintf('WARNING: stress did not clip!\n'); else, fprintf('stress: %d clip events\n', wc); end
writematrix(d_s,  fullfile(vecdir, 'd_stress.txt'));
writematrix(X_s,  fullfile(vecdir, 'X_stress.txt'));
writematrix(e_s(:,1), fullfile(vecdir, 'e_stress_expected.txt'));
writematrix(y_s(:,1), fullfile(vecdir, 'y_stress.txt'));
writematrix(w0,   fullfile(vecdir, 'w0_stress.txt'));
writematrix(Ws,   fullfile(vecdir, 'w_stress_snapshots.txt'));
fprintf('Vectors saved to %s (N=%d)\n', vecdir, size(d_int,1));

function [e, yq, W1, W2, wclips] = sign_sign_dump(d, X, L, Fw, MEXP, w0)
    % identical arithmetic to nlms_fx('sign_sign'); channel 1 uses w0 (if given), channel 2 starts at 0.
    N = size(d,1); M = 3*L; Ww = Fw+3;
    wmax = 2^(Ww-1)-1; wmin = -2^(Ww-1); half = 2^(Fw-1); sc = 2^Fw; stp = 2^(Fw-MEXP);
    e = zeros(N,2); yq = zeros(N,2); wclips = 0;
    nSnap = floor(N/1000) + 2;
    Wsn = zeros(M, nSnap, 2);
    W = zeros(M,2); if ~isempty(w0), W(:,1) = w0; end
    Wsn(:,1,:) = reshape(W, M, 1, 2);
    Bm = zeros(L,3);
    for n = 1:N
        Bm = [X(n,:); Bm(1:L-1,:)];
        buf = Bm(:);
        y  = floor((sum(W .* buf, 1) + half) / sc);
        en = min(127, max(-128, d(n,:) - y));
        e(n,:) = en; yq(n,:) = y;
        Wn = W + sign(buf) .* sign(en) * stp;
        wclips = wclips + sum(any(Wn > wmax | Wn < wmin, 1));
        W = min(wmax, max(wmin, Wn));
        if mod(n,1000) == 0, Wsn(:, floor(n/1000)+1, :) = reshape(W, M, 1, 2); end
    end
    Wsn(:, end, :) = reshape(W, M, 1, 2);
    W1 = Wsn(:,:,1); W2 = Wsn(:,:,2);
end
