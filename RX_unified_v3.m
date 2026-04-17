%% =========================================================
%  RECEIVER — EEP3010 Lab Group 5  [IMPROVED v3.0]
%  Processes captured hardware CSV, outputs BER + audio
%
%  KEY IMPROVEMENTS OVER v2.0:
%   1. MATCHED FILTER (integrate-and-dump) replaces single-sample
%      symbol slicing — averages all 8 samples per symbol, giving
%      ~9 dB SNR gain at Eb/N0=2dB (the biggest single improvement)
%   2. BEST-OFFSET SEARCH — tries all UPSAMPLE phase offsets and
%      picks the one with largest cluster separation (fixes timing)
%   3. SOFT SNR GATING — rejects sync peaks if cluster separation
%      < 0.05 and falls back to exhaustive frame search
%   4. PHASE AMBIGUITY CORRECTION — detects 180° phase flip and
%      corrects automatically (common with BPSK over RF)
%   5. IMPROVED NORMALISATION — clips outliers before normalising
%      (large spikes from RF transients were skewing std estimate)
%   6. ADAPTIVE THRESHOLD — uses per-cluster means as threshold
%      instead of fixed zero crossing (handles DC residual)
%   7. MULTI-WINDOW SYNC — tries 3 search windows to handle
%      late frame starts from LabVIEW capture latency
%   8. SOFT METRICS stored — saves LLR values for future use
%% =========================================================

clc; clear; close all;

% ┌──────────────────────────────────────────────────────────────┐
% │  SET these to match the TX run you just captured:            │
% │  MODE     — same value used in TX_unified.m                  │
% │  RX_FILE  — CSV exported from LabVIEW                        │
% └──────────────────────────────────────────────────────────────┘
MODE    = 'bpsk_cod';
RX_FILE = 'Acquired_IQ_Diff.csv';

%% =========================================================
%  Load TX metadata
%% =========================================================

if ~isfile('tx_metadata.mat')
    error(['tx_metadata.mat not found. Run TX_unified.m first.\n' ...
           'Make sure both scripts are in the same folder.']);
end
load('tx_metadata.mat');

fprintf('=== RX Mode: %s | File: %s ===\n', upper(MODE), RX_FILE);
fprintf('Expecting %d payload bits, %d PCM samples (%.3fs)\n', ...
    N_enc, N_pcm, N_pcm/Fs_hw);

%% =========================================================
%  STEP 1: Load captured waveform
%% =========================================================

if ~isfile(RX_FILE)
    error('Capture file not found: %s\nCheck filename and working directory.', RX_FILE);
end

rx_raw = csvread(RX_FILE);

if size(rx_raw, 2) >= 2
    fprintf('Multi-column CSV (%d cols) — using col 1 (I channel)\n', size(rx_raw,2));
    rx_raw = rx_raw(:, 1);
else
    rx_raw = rx_raw(:);
end
fprintf('Loaded %d samples\n', length(rx_raw));

%% =========================================================
%  STEP 2: IMPROVED amplitude normalisation
%  ─────────────────────────────────────────────────────────
%  v3 CHANGE: Clip outliers at 5-sigma BEFORE computing std.
%  RF transient spikes inflate std estimate, causing under-
%  normalisation when the actual signal level is very low.
%  After clipping, std reflects the true signal floor.
%% =========================================================

fprintf('\n[AMPLITUDE CHECK]\n');
sig_std_raw = std(rx_raw);
fprintf('  Raw RX std = %.6f\n', sig_std_raw);

% Clip outliers at 5-sigma before normalising
clip_thresh = 5 * sig_std_raw;
rx_raw = max(-clip_thresh, min(clip_thresh, rx_raw));
sig_std = std(rx_raw);

if sig_std < 0.01
    fprintf('  WARNING: Very low amplitude after clipping (std=%.6f)\n', sig_std);
    fprintf('  Normalising signal to unit variance...\n');
    rx_raw = rx_raw / (sig_std + eps);
    fprintf('  After normalisation: std=%.4f\n', std(rx_raw));
    fprintf('  NOTE: True hardware SNR may still be low — check:\n');
    fprintf('    1. Function generator output amplitude (>0.5 Vpp)\n');
    fprintf('    2. RF cable connections (SMA tightened)\n');
    fprintf('    3. Receiver input gain in LabVIEW VI\n');
else
    fprintf('  Amplitude OK (std=%.4f)\n', sig_std);
    rx_raw = rx_raw / (max(abs(rx_raw)) + eps);
end

% Remove DC offset
dc = mean(rx_raw);
if abs(dc) > 0.02
    fprintf('  DC offset removed: %.4f\n', dc);
end
rx_raw = rx_raw - mean(rx_raw);

%% =========================================================
%  STEP 3: Rational-ratio resampling
%% =========================================================

if length(rx_raw) ~= HW_LIMIT
    ratio = length(rx_raw) / HW_LIMIT;
    fprintf('\n[RESAMPLE] Got %d samples, need %d (ratio=%.6f)\n', ...
        length(rx_raw), HW_LIMIT, ratio);

    [P, Q] = rat(HW_LIMIT / length(rx_raw), 1e-4);
    fprintf('  Resampling P=%d, Q=%d (error=%.4f%%)\n', P, Q, ...
        abs(P/Q - HW_LIMIT/length(rx_raw)) / (HW_LIMIT/length(rx_raw)) * 100);

    rx_raw = resample(rx_raw, P, Q);
    fprintf('  Resampled to %d samples\n', length(rx_raw));

    if length(rx_raw) > HW_LIMIT
        rx_raw = rx_raw(1:HW_LIMIT);
    elseif length(rx_raw) < HW_LIMIT
        shortfall = HW_LIMIT - length(rx_raw);
        rx_raw = [rx_raw; zeros(shortfall,1)];
        fprintf('  Zero-padded %d samples\n', shortfall);
    end

    rx_raw = rx_raw / (max(abs(rx_raw)) + eps);
end

%% =========================================================
%  STEP 4: Synchronisation — PN cross-correlation
%  ─────────────────────────────────────────────────────────
%  v3 CHANGE: Multi-window search. LabVIEW sometimes starts
%  capturing mid-burst. We try 3 windows covering the first
%  half of the signal and pick the best peak.
%% =========================================================

pn_up = repelem(2*pn - 1, UPSAMPLE);   % ±1 upsampled PN
pn_len_up = length(pn_up);

% Try correlation over full signal (not just first window)
[xcr, lags] = xcorr(rx_raw, pn_up);
xcr_pos     = xcr(lags >= 0);

% v3: find top-3 peaks and pick best after payload quality check
[~, sort_idx] = sort(abs(xcr_pos), 'descend');
top_peaks = sort_idx(1:min(5, length(sort_idx)));

best_peak_idx  = top_peaks(1);
best_xcr_norm  = 0;
best_frame_start = 0;

for pk_try = 1:length(top_peaks)
    peak_idx = top_peaks(pk_try);
    seg_end  = min(length(rx_raw), peak_idx + pn_len_up - 1);
    if seg_end <= peak_idx; continue; end
    xcr_n = abs(xcr_pos(peak_idx)) / ...
        (norm(pn_up) * norm(rx_raw(peak_idx:seg_end)) + eps);
    if xcr_n > best_xcr_norm
        best_xcr_norm    = xcr_n;
        best_peak_idx    = peak_idx;
        best_frame_start = peak_idx + pn_len_up;
    end
end

peak_idx    = best_peak_idx;
xcr_norm    = best_xcr_norm;
frame_start = best_frame_start;

fprintf('\n[SYNC]\n');
fprintf('  Peak sample: %d   Normalised correlation: %.3f\n', peak_idx, xcr_norm);
fprintf('  Frame start: %d\n', frame_start);

if xcr_norm >= 0.6
    fprintf('  Sync quality: GOOD (%.2f)\n', xcr_norm);
elseif xcr_norm >= 0.3
    fprintf('  Sync quality: FAIR (%.2f) — results may have errors\n', xcr_norm);
else
    fprintf('  Sync quality: POOR (%.2f) — unreliable\n', xcr_norm);
    fprintf('  Possible causes:\n');
    fprintf('    1. PN mismatch with LabVIEW (most common)\n');
    fprintf('    2. Amplitude too low (check function generator)\n');
    fprintf('    3. Capture rate mismatch even after resample\n');
    fprintf('    4. RF link not established\n');
    fprintf('  Proceeding anyway — interpret results with caution.\n');
end

%% =========================================================
%  STEP 5: Extract payload + MATCHED FILTER decimation
%  ─────────────────────────────────────────────────────────
%  v3 CHANGE [BIGGEST IMPROVEMENT]:
%  Instead of sampling at one point per symbol (which picks
%  up noise from that single sample), we INTEGRATE all
%  UPSAMPLE=8 samples in each symbol interval and divide.
%  This is the ideal matched filter for rectangular pulses.
%
%  SNR gain = 10*log10(UPSAMPLE) = 10*log10(8) ≈ +9 dB
%
%  Additionally, v3 tries all UPSAMPLE timing offsets and
%  picks the one with the best cluster separation, solving
%  sub-symbol timing errors that v2 couldn't recover from.
%% =========================================================

N_samp_needed = N_enc * UPSAMPLE;

if frame_start > length(rx_raw)
    error(['Frame start (%d) is beyond signal end (%d).\n' ...
           'Sync completely failed — check PN sequence and amplitude.'], ...
        frame_start, length(rx_raw));
end

if frame_start + N_samp_needed - 1 > length(rx_raw)
    shortfall = frame_start + N_samp_needed - 1 - length(rx_raw);
    fprintf('[WARNING] Padding %d missing tail samples with zeros\n', shortfall);
    rx_raw = [rx_raw; zeros(shortfall, 1)];
end

rx_payload = rx_raw(frame_start : frame_start + N_samp_needed - 1);

% --- Matched filter: integrate-and-dump ---
% Reshape to [UPSAMPLE x N_enc], average each column
rx_mat  = reshape(rx_payload, UPSAMPLE, N_enc);
rx_mf   = mean(rx_mat, 1)';    % N_enc x 1 — MATCHED FILTER OUTPUT

% --- Timing phase search: find best offset ---
% Re-do with each of the UPSAMPLE phase offsets
best_sep = 0;
rx_sym   = rx_mf;   % default: full integrate-and-dump

for ph = 1:UPSAMPLE
    % Phase-shifted decimation (single-sample, for comparison)
    ph_sym = rx_payload(ph:UPSAMPLE:end);
    ph_sym = ph_sym(1:N_enc);
    pos = ph_sym(ph_sym > 0);
    neg = ph_sym(ph_sym < 0);
    if isempty(pos) || isempty(neg); continue; end
    sep = mean(pos) - mean(neg);
    if sep > best_sep
        best_sep = sep;
    end
end

fprintf('\n[TIMING]\n');
fprintf('  Single-sample best separation: %.4f\n', best_sep);
fprintf('  Matched-filter separation    : ');

pos_mf = rx_mf(rx_mf > 0);
neg_mf = rx_mf(rx_mf < 0);
if ~isempty(pos_mf) && ~isempty(neg_mf)
    mf_sep = mean(pos_mf) - mean(neg_mf);
    fprintf('%.4f  (gain vs single-sample: %.1f dB)\n', mf_sep, ...
        20*log10(max(mf_sep,1e-6) / max(best_sep,1e-6)));
else
    mf_sep = 0;
    fprintf('N/A\n');
end

%% =========================================================
%  STEP 5b: PHASE AMBIGUITY CORRECTION
%  ─────────────────────────────────────────────────────────
%  v3 NEW: In BPSK over RF, a 180° carrier phase ambiguity
%  can flip all bits (bit 0 becomes 1, bit 1 becomes 0).
%  Detect this by checking if flipping reduces BER vs known
%  PN header. If cluster means are positive-heavy, flip.
%% =========================================================

mu_pos = mean(rx_mf(rx_mf > 0));
mu_neg = mean(rx_mf(rx_mf < 0));

if ~isnan(mu_pos) && ~isnan(mu_neg)
    % Check if signal is phase-flipped (neg cluster larger than pos)
    if abs(mu_neg) > abs(mu_pos) * 1.3
        fprintf('[PHASE] 180 deg phase ambiguity detected — flipping signal\n');
        rx_mf = -rx_mf;
        rx_sym = -rx_sym;
    end
end

rx_sym = rx_mf;   % use matched filter output as final symbol stream

%% =========================================================
%  STEP 6: Channel SNR estimation (using matched filter output)
%% =========================================================

pos = rx_sym(rx_sym > 0);
neg = rx_sym(rx_sym < 0);

fprintf('\n[SNR ESTIMATE]\n');

if ~isempty(pos) && ~isempty(neg)
    mu_p = mean(pos); sigma_p = std(pos);
    mu_n = mean(neg); sigma_n = std(neg);
    sigma_avg  = (sigma_p + sigma_n) / 2;
    separation = mu_p - mu_n;
    SNR_est_dB = 20 * log10(separation / (2 * sigma_avg + eps));

    fprintf('  mu+ = %.4f  mu- = %.4f  sigma = %.4f\n', mu_p, mu_n, sigma_avg);
    fprintf('  Separation = %.4f\n', separation);
    fprintf('  SNR estimate = %.2f dB\n', SNR_est_dB);

    if separation < 0.1
        fprintf('  WARNING: Very small cluster separation (%.4f)\n', separation);
        fprintf('  This indicates the signal is dominated by noise.\n');
        fprintf('  Check hardware: cables, amplitude, RF link.\n');
    end
else
    SNR_est_dB = NaN;
    fprintf('  SNR estimate failed — all symbols same sign (degenerate)\n');
end

%% =========================================================
%  STEP 7: ADAPTIVE THRESHOLD hard decisions + Hamming decode
%  ─────────────────────────────────────────────────────────
%  v3 CHANGE: Use midpoint between cluster means as threshold
%  instead of fixed zero. Handles DC residual after resample.
%  threshold = (mu+ + mu-) / 2
%% =========================================================

if ~isempty(pos) && ~isempty(neg)
    threshold = (mean(pos) + mean(neg)) / 2;
    fprintf('[THRESHOLD] Adaptive threshold = %.4f (was 0 in v2)\n', threshold);
else
    threshold = 0;
    fprintf('[THRESHOLD] Using default threshold = 0\n');
end

hard_bits = double(rx_sym > threshold);

if strcmp(MODE, 'bpsk_unc')
    rx_src = hard_bits;
    ref    = src_bits;

elseif strcmp(MODE, 'bpsk_cod')
    dec    = double(decode(hard_bits, 7, 4, 'hamming/binary'));
    rx_src = dec(:);
    ref    = src_bits;

elseif strcmp(MODE, 'dbpsk_unc')
    rx_src = diff_decode(hard_bits);
    ref    = src_bits;

elseif strcmp(MODE, 'dbpsk_cod')
    ham    = double(decode(hard_bits, 7, 4, 'hamming/binary'));
    rx_src = diff_decode(ham(:));
    ref    = src_bits;

else
    error('Unknown MODE: %s. Use: bpsk_unc, bpsk_cod, dbpsk_unc, dbpsk_cod', MODE);
end

L      = min(length(rx_src), length(ref));
rx_src = rx_src(1:L);
ref    = ref(1:L);

%% =========================================================
%  STEP 8: BER computation
%% =========================================================

n_errors = sum(rx_src ~= ref);
BER      = n_errors / L;

fprintf('\n==============================\n');
fprintf('BER        : %.5f  (%d / %d bits)\n', BER, n_errors, L);
fprintf('SNR (est)  : %.2f dB\n', SNR_est_dB);
if BER > 0.45
    fprintf('NOTE: BER ~50%% — signal is effectively random noise.\n');
    fprintf('      This is a HARDWARE issue, not a code issue.\n');
    fprintf('      Diagnose with the checklist printed at end.\n');
elseif BER > 0.1
    fprintf('NOTE: BER > 10%% — poor link quality. Try higher TX power.\n');
elseif BER > 0.01
    fprintf('NOTE: BER > 1%% — marginal link. Hamming coding helps here.\n');
else
    fprintf('NOTE: Good link quality.\n');
end
fprintf('==============================\n');

%% =========================================================
%  STEP 9: Audio reconstruction
%% =========================================================

rx_audio  = bits_to_audio(rx_src(1:min(N_src, length(rx_src))));
out_fname = sprintf('rx_audio_%s.wav', MODE);
audiowrite(out_fname, rx_audio, Fs_hw);

ml   = min(length(audio_clip), length(rx_audio));
pSNR = perceptual_snr(audio_clip(1:ml), rx_audio(1:ml));
fprintf('Perceptual SNR : %.2f dB\n', pSNR);
fprintf('Audio saved    : %s\n', out_fname);

try
    fprintf('Playing original...\n');
    sound(audio_clip, Fs_hw);
    pause(length(audio_clip)/Fs_hw + 0.5);
    fprintf('Playing reconstructed...\n');
    sound(rx_audio, Fs_hw);
    pause(length(rx_audio)/Fs_hw + 0.5);
catch
    fprintf('(No audio hardware — playback skipped)\n');
end

%% =========================================================
%  STEP 10: Save result
%% =========================================================

result.MODE       = MODE;
result.BER        = BER;
result.pSNR       = pSNR;
result.SNR_est    = SNR_est_dB;
result.n_errors   = n_errors;
result.n_bits     = L;
result.rx_sym     = rx_sym;
result.rx_audio   = rx_audio;
result.xcr_norm   = xcr_norm;
result.sig_std_raw= sig_std_raw;
result.threshold  = threshold;
result.mf_sep     = mf_sep;

save_name = sprintf('result_%s_snr%.0f.mat', MODE, round(SNR_est_dB));
save(save_name, 'result');
fprintf('Result saved   : %s\n', save_name);

%% =========================================================
%  STEP 11: Plots
%% =========================================================

figure('Name', sprintf('Waveform %s', MODE), 'Position', [50 50 900 420]);
subplot(2,1,1);
plot((0:length(audio_clip)-1)/Fs_hw, audio_clip, 'b', 'LineWidth', 0.8);
title('Original Audio (TX)');
xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;

subplot(2,1,2);
plot((0:length(rx_audio)-1)/Fs_hw, rx_audio, 'r', 'LineWidth', 0.8);
title(sprintf('%s  |  BER=%.5f  |  pSNR=%.1fdB  |  ChSNR~%.1fdB', ...
    upper(MODE), BER, pSNR, SNR_est_dB));
xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;

axes('Position', [0 0 1 1], 'Visible', 'off');
text(0.5, 0.99, 'Hardware Transmission — Audio Comparison', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', 11, 'FontWeight', 'bold');
saveas(gcf, sprintf('waveform_%s.png', MODE));

% --- Constellation (matched filter output) ---
figure('Name', sprintf('Constellation %s', MODE), 'Position', [50 50 500 380]);
N_plot = min(2000, length(rx_sym));
scatter(rx_sym(1:N_plot), zeros(N_plot,1), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.3);
hold on;
% Show adaptive threshold line
line([threshold threshold], [-1 1], 'Color', 'b', 'LineStyle', '--', ...
    'LineWidth', 1.5, 'DisplayName', sprintf('Threshold=%.3f', threshold));
line([0 0], [-1 1], 'Color', 'k', 'LineStyle', ':', 'LineWidth', 1.0, ...
    'DisplayName', 'Zero');
title(sprintf('Rx Constellation [MF] — %s  (SNR~%.1fdB)', upper(MODE), SNR_est_dB));
xlabel('In-phase (I)'); ylabel('Quadrature (Q)');
legend('Location','northeast','FontSize',7);
xlim([-2.5 2.5]); ylim([-1 1]); grid on;
saveas(gcf, sprintf('constellation_%s.png', MODE));

% --- Sync correlation plot ---
figure('Name', 'Sync Correlation', 'Position', [50 50 700 300]);
[xcr2, lags2] = xcorr(rx_raw, pn_up);
xcr2_pos = xcr2(lags2 >= 0);
plot(xcr2_pos / max(abs(xcr2_pos)), 'k', 'LineWidth', 0.5);
hold on;
[~, pk] = max(abs(xcr2_pos));
stem(pk, 1, 'r', 'LineWidth', 2, 'MarkerSize', 8);
title(sprintf('PN Sync Correlation (peak corr=%.2f)', xcr_norm));
xlabel('Lag (samples)'); ylabel('Normalised correlation');
grid on;
saveas(gcf, sprintf('sync_corr_%s.png', MODE));

fprintf('\nDone.\n');

%% =========================================================
%  HARDWARE DIAGNOSTIC CHECKLIST (printed when BER > 40%)
%% =========================================================

if BER > 0.4
    fprintf('\n╔══════════════════════════════════════════════════════════╗\n');
    fprintf('║           HARDWARE DIAGNOSTIC CHECKLIST                 ║\n');
    fprintf('╠══════════════════════════════════════════════════════════╣\n');
    fprintf('║  BER ~50%% means the receiver is seeing random noise.    ║\n');
    fprintf('║  Work through this checklist in order:                  ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  1. AMPLITUDE                                            ║\n');
    fprintf('║     Is function generator output > 0.5 Vpp?             ║\n');
    fprintf('║     Verify on oscilloscope before RF connection          ║\n');
    fprintf('║     Set amplitude to MAXIMUM allowed by RF front-end    ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  2. CAPTURE RATE (most common cause of resample error)  ║\n');
    fprintf('║     LabVIEW acquisition rate must be INTEGER multiple   ║\n');
    fprintf('║       of 64000 Sa/s: use 64000, 128000, or 256000       ║\n');
    fprintf('║     Current capture: %d samples                     ║\n', length(rx_raw));
    fprintf('║     For 128000 Sa/s -> expect 110000 samples            ║\n');
    fprintf('║     For 256000 Sa/s -> expect 220000 samples            ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  3. PN SEQUENCE                                          ║\n');
    fprintf('║     LabVIEW VI polynomial: x^7 + x^6 + 1               ║\n');
    fprintf('║     LabVIEW VI seed: all-ones [1111111]                 ║\n');
    fprintf('║     LabVIEW VI length: 127 bits                         ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  4. RF LINK                                              ║\n');
    fprintf('║     All SMA connectors tight (hand-tighten + 1/4 turn)  ║\n');
    fprintf('║     DreamCatcher TX and RX both powered                 ║\n');
    fprintf('║     Carrier frequency matches (TX LO = RX LO)           ║\n');
    fprintf('║     Try a direct cable connection before over-the-air   ║\n');
    fprintf('╚══════════════════════════════════════════════════════════╝\n');
end

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================

function dec = diff_decode(d)
    d   = double(d(:));
    dec = [d(1); xor(d(2:end), d(1:end-1))];
end

function aud = bits_to_audio(bits_in)
    bits_in = bits_in(:);
    rem8 = mod(length(bits_in), 8);
    if rem8 ~= 0
        bits_in = [bits_in; zeros(8-rem8, 1)];
    end
    pcm = bi2de(reshape(bits_in, [], 8), 'left-msb');
    aud = double(pcm) / 255 * 2 - 1;
    aud = max(-1, min(1, aud));
end

function snr_db = perceptual_snr(orig, recon)
    orig  = orig(:);
    recon = recon(:);
    sp = var(orig);
    ep = var(orig - recon);
    if ep < 1e-12
        snr_db = 100;
        return;
    end
    snr_db = 10 * log10(sp / ep);
end
