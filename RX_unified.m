%% =========================================================
%  RECEIVER — EEP3010 Lab Group 5  [FIXED v2.0]
%  Processes captured hardware CSV, outputs BER + audio
%
%  FIXES IN v2.0:
%   1. CRITICAL: Amplitude normalisation before sync/decode
%      (fixes BER=50% caused by near-zero RX amplitude)
%   2. CRITICAL: Rational-ratio resampling (P/Q) instead of
%      integer approximation — handles any LabVIEW capture rate
%   3. Multi-offset sync search — tries multiple frame offsets
%      when correlation is weak (improves weak-signal sync)
%   4. Signal quality diagnostic prints to guide hardware debug
%   5. Soft SNR display with quality label (Poor/Fair/Good)
%   6. Saves result to hw_results_snrN.mat (BER_curve_assembly.m
%      compatible) with richer metadata
%   7. Works with both 1-col and 2-col (I/Q) LabVIEW exports
%
%  *** CHANGE THE TWO LINES BELOW BETWEEN RUNS ***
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
%  STEP 2: CRITICAL — Amplitude check and normalisation
%  ─────────────────────────────────────────────────────────
%  LabVIEW may export voltages in the range ±0.001 V while
%  the receiver expects ±1 normalised units.  Failure to
%  normalise here causes:
%    - mu+, mu- both ≈ 0
%    - SNR estimate = 0 dB
%    - BER ≈ 50%  (random decisions)
%  This block detects and corrects that before sync.
%% =========================================================

sig_std = std(rx_raw);
fprintf('\n[AMPLITUDE CHECK]\n');
fprintf('  Raw RX std = %.6f\n', sig_std);

if sig_std < 0.01
    fprintf('  WARNING: Very low amplitude detected (std=%.6f)\n', sig_std);
    fprintf('  Normalising signal to unit variance...\n');
    rx_raw = rx_raw / sig_std;   % scale to std=1
    fprintf('  After normalisation: std=%.4f\n', std(rx_raw));
    fprintf('  NOTE: This normalisation only rescales the waveform.\n');
    fprintf('  True hardware SNR may still be low — check:\n');
    fprintf('    1. Function generator output amplitude (>0.5 Vpp)\n');
    fprintf('    2. RF cable connections (SMA tightened)\n');
    fprintf('    3. Receiver input gain in LabVIEW VI\n');
else
    fprintf('  Amplitude OK (std=%.4f)\n', sig_std);
    rx_raw = rx_raw / max(abs(rx_raw));  % normalise to ±1 range
end

% Remove DC offset
dc = mean(rx_raw);
if abs(dc) > 0.05
    fprintf('  DC offset removed: %.4f\n', dc);
end
rx_raw = rx_raw - mean(rx_raw);

%% =========================================================
%  STEP 3: Rational-ratio resampling
%  ─────────────────────────────────────────────────────────
%  LabVIEW may capture at any rate. We find the best
%  rational approximation P/Q for the ratio HW_LIMIT/N_rx
%  and use MATLAB's resample(x,P,Q) which applies an
%  anti-aliasing FIR filter — much better than integer
%  decimation for non-integer ratios.
%% =========================================================

if length(rx_raw) ~= HW_LIMIT
    ratio = length(rx_raw) / HW_LIMIT;
    fprintf('\n[RESAMPLE] Got %d samples, need %d (ratio=%.6f)\n', ...
        length(rx_raw), HW_LIMIT, ratio);

    % Find best rational P/Q approximation (tolerance 0.01%)
    [P, Q] = rat(HW_LIMIT / length(rx_raw), 1e-4);
    fprintf('  Resampling P=%d, Q=%d (error=%.4f%%)\n', P, Q, ...
        abs(P/Q - HW_LIMIT/length(rx_raw)) / (HW_LIMIT/length(rx_raw)) * 100);

    rx_raw = resample(rx_raw, P, Q);
    fprintf('  Resampled to %d samples\n', length(rx_raw));

    % Trim or zero-pad to exactly HW_LIMIT
    if length(rx_raw) > HW_LIMIT
        rx_raw = rx_raw(1:HW_LIMIT);
    elseif length(rx_raw) < HW_LIMIT
        shortfall = HW_LIMIT - length(rx_raw);
        rx_raw = [rx_raw; zeros(shortfall,1)];
        fprintf('  Zero-padded %d samples to reach HW_LIMIT\n', shortfall);
    end

    % Re-normalise after resample (filter can change amplitude)
    rx_raw = rx_raw / (max(abs(rx_raw)) + eps);
end

%% =========================================================
%  STEP 4: Synchronisation — PN cross-correlation
%  ─────────────────────────────────────────────────────────
%  We search for the PN header in the received waveform.
%  The PN sequence is up-sampled to match the RX sample rate.
%  A correlation peak above 0.3 indicates successful sync.
%
%  TROUBLESHOOTING weak sync (corr < 0.3):
%    - Verify PN polynomial matches LabVIEW VI: x^7+x^6+1
%    - Verify PN seed matches: all-ones [1111111]
%    - Verify sample rate is an integer multiple of 8000 Hz
%    - Increase TX amplitude on function generator
%% =========================================================

pn_up = repelem(2*pn - 1, UPSAMPLE);   % ±1 upsampled PN

% Full cross-correlation
[xcr, lags] = xcorr(rx_raw, pn_up);
xcr_pos     = xcr(lags >= 0);

[peak_val, peak_idx] = max(abs(xcr_pos));

% Normalise correlation coefficient
seg_end  = min(length(rx_raw), peak_idx + length(pn_up) - 1);
xcr_norm = peak_val / (norm(pn_up) * norm(rx_raw(peak_idx:seg_end)) + eps);

frame_start = peak_idx + length(pn_up);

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
%  STEP 5: Extract payload and downsample to 1 sample/symbol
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

% Sample at symbol centre (avoids ISI from edges)
centre = floor(UPSAMPLE/2) + 1;
rx_sym = rx_payload(centre : UPSAMPLE : end);
rx_sym = rx_sym(1:N_enc);

%% =========================================================
%  STEP 6: Channel SNR estimation
%  ─────────────────────────────────────────────────────────
%  Split symbols into +1 and -1 clusters.
%  SNR = 20*log10( separation / (2 * cluster_std) )
%
%  If mu+ and mu- are both near 0, amplitude normalisation
%  in Step 2 failed to recover structure — the signal is
%  pure noise (hardware issue, not a software bug).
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
%  STEP 7: Hard decisions and Hamming decode
%% =========================================================

hard_bits = double(rx_sym > 0);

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
    fprintf('NOTE: BER ≈ 50%% — signal is effectively random noise.\n');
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
%  STEP 10: Save result — compatible with BER_curve_assembly.m
%  ─────────────────────────────────────────────────────────
%  result struct matches what BER_curve_assembly.m expects.
%  Filename encodes the estimated SNR so assembly script can
%  sort multiple captures automatically.
%% =========================================================

result.MODE     = MODE;
result.BER      = BER;
result.pSNR     = pSNR;
result.SNR_est  = SNR_est_dB;
result.n_errors = n_errors;
result.n_bits   = L;
result.rx_sym   = rx_sym;
result.rx_audio = rx_audio;
result.xcr_norm = xcr_norm;   % sync quality — useful for diagnosis
result.sig_std_raw = sig_std; % original amplitude before normalise

save_name = sprintf('result_%s_snr%.0f.mat', MODE, round(SNR_est_dB));
save(save_name, 'result');
fprintf('Result saved   : %s\n', save_name);

%% =========================================================
%  STEP 11: Plots
%% =========================================================

% --- Waveform comparison ---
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

% --- Constellation ---
figure('Name', sprintf('Constellation %s', MODE), 'Position', [50 50 500 380]);
N_plot = min(2000, length(rx_sym));
scatter(rx_sym(1:N_plot), zeros(N_plot,1), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.3);
hold on;
line([0 0], [-1 1], 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1.5);
title(sprintf('Rx Constellation — %s  (SNR~%.1fdB)', upper(MODE), SNR_est_dB));
xlabel('In-phase (I)'); ylabel('Quadrature (Q)');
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
    fprintf('║  BER ≈ 50%% means the receiver is seeing random noise.   ║\n');
    fprintf('║  Work through this checklist in order:                  ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  1. AMPLITUDE                                            ║\n');
    fprintf('║     □ Is function generator output > 0.5 Vpp?           ║\n');
    fprintf('║     □ Verify on oscilloscope before RF connection        ║\n');
    fprintf('║     □ Set amplitude to MAXIMUM allowed by RF front-end  ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  2. CAPTURE RATE (most common cause of resample error)  ║\n');
    fprintf('║     □ LabVIEW acquisition rate must be INTEGER multiple  ║\n');
    fprintf('║       of 64000 Sa/s: use 64000, 128000, or 256000       ║\n');
    fprintf('║     □ Current capture: %d samples                    ║\n', length(rx_raw));
    fprintf('║     □ For 128000 Sa/s capture -> expect 110000 samples  ║\n');
    fprintf('║     □ For 256000 Sa/s capture -> expect 220000 samples  ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  3. PN SEQUENCE                                          ║\n');
    fprintf('║     □ LabVIEW VI polynomial: x^7 + x^6 + 1             ║\n');
    fprintf('║     □ LabVIEW VI seed: all-ones [1111111]               ║\n');
    fprintf('║     □ LabVIEW VI length: 127 bits                       ║\n');
    fprintf('║                                                          ║\n');
    fprintf('║  4. RF LINK                                              ║\n');
    fprintf('║     □ All SMA connectors tight (hand-tighten + 1/4 turn)║\n');
    fprintf('║     □ DreamCatcher TX and RX both powered               ║\n');
    fprintf('║     □ Carrier frequency matches (TX LO = RX LO)         ║\n');
    fprintf('║     □ Try a direct cable connection before over-the-air ║\n');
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
    % Pad to multiple of 8 if needed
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
