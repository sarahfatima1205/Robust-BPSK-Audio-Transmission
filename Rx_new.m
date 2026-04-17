%% =========================================================
%  RECEIVER — EEP3010 Lab Group 5  [ROBUST v3.2]
%  Processes captured hardware CSV, outputs BER + audio
%
%  FIXES:
%    - No 'end' inside min() – replaced with length()
%    - Fractional symbol timing without destructive resampling
%    - CFO estimation and correction
%    - Convolution‑based sync (more reliable)
%    - Phase ambiguity resolved via PN header
%    - Aborts if signal amplitude is pure noise
%% =========================================================

clc; clear; close all;

% ┌──────────────────────────────────────────────────────────────┐
% │  SET these to match the TX run you just captured:            │
% └──────────────────────────────────────────────────────────────┘
MODE    = 'bpsk_cod';          % change as needed: bpsk_unc, bpsk_cod, dbpsk_unc, dbpsk_cod
RX_FILE = 'Acquired_IQ_Diff.csv';

%% =========================================================
%  Load TX metadata (must have been saved by TX_unified.m)
%% =========================================================
if ~isfile('tx_metadata.mat')
    error('tx_metadata.mat not found. Run TX_unified.m first.');
end
load('tx_metadata.mat');

% Ensure DAC_RATE exists (older metadata may not have it)
if ~exist('DAC_RATE', 'var')
    DAC_RATE = Fs_hw * UPSAMPLE;   % 64000 Sa/s
end

fprintf('=== RX Mode: %s | File: %s ===\n', upper(MODE), RX_FILE);
fprintf('Expecting %d payload bits, %d PCM samples (%.3fs)\n', ...
    N_enc, N_pcm, N_pcm/Fs_hw);

%% =========================================================
%  STEP 1: Load captured waveform
%% =========================================================
if ~isfile(RX_FILE)
    error('Capture file not found: %s', RX_FILE);
end

rx_raw = csvread(RX_FILE);
if size(rx_raw, 2) >= 2
    fprintf('Multi-column CSV (%d cols) — using I channel (col 1)\n', size(rx_raw,2));
    rx_raw = rx_raw(:, 1);
else
    rx_raw = rx_raw(:);
end
fprintf('Loaded %d samples\n', length(rx_raw));

%% =========================================================
%  STEP 2: Amplitude check – abort if noise floor
%% =========================================================
sig_std = std(rx_raw);
fprintf('\n[AMPLITUDE CHECK] std = %.6f\n', sig_std);

if sig_std < 1e-4
    error(['Signal amplitude too low (std=%.2e).\n' ...
           'Increase function generator output (>0.5 Vpp) and check cables.'], sig_std);
elseif sig_std < 0.01
    fprintf('  Low amplitude. Normalising but results may be poor.\n');
    rx_raw = rx_raw / sig_std;
else
    fprintf('  Amplitude OK. Normalising to ±1.\n');
    rx_raw = rx_raw / max(abs(rx_raw));
end

% Remove DC offset
rx_raw = rx_raw - mean(rx_raw);

%% =========================================================
%  STEP 3: Carrier Frequency Offset (CFO) estimation
%  (squaring method – works for BPSK)
%% =========================================================
N_fft = 2^nextpow2(min(length(rx_raw), 200000));
sig_sq = rx_raw(1:min(N_fft, length(rx_raw))).^2;
Fsq = abs(fft(sig_sq, N_fft));
Fsq(1:5) = 0;   % remove DC
[~, idx] = max(Fsq);
f_cfo = (idx-1) / N_fft;
if f_cfo > 0.5, f_cfo = f_cfo - 1; end
f_cfo = f_cfo / 2;   % because squaring doubles frequency
fprintf('\n[CFO ESTIMATE] %.6f cycles/sample\n', f_cfo);

% Apply CFO correction (treat signal as real part of complex)
t_vec = (0:length(rx_raw)-1)';
rx_corr = rx_raw .* cos(2*pi*f_cfo*t_vec);   % real‑only correction
% (For IQ signals, use complex multiplication: rx_cplx .* exp(-1j*2*pi*f_cfo*t_vec))

%% =========================================================
%  STEP 4: Fractional samples per symbol
%  No resampling – we will interpolate at symbol times
%% =========================================================
N_symbols_total = PN_LEN + N_enc;      % total symbols in frame
spsym_rx = length(rx_corr) / N_symbols_total;
fprintf('\n[SYMBOL TIMING] Samples per symbol = %.4f (ideal = %d)\n', spsym_rx, UPSAMPLE);

%% =========================================================
%  STEP 5: Synchronisation using convolution (robust)
%% =========================================================
% Create PN reference at TX sample rate
pn_up = repelem(2*pn - 1, UPSAMPLE);   % ±1, length = PN_LEN * UPSAMPLE

% Interpolate PN reference to RX sample rate
tx_time = (0:length(pn_up)-1) / DAC_RATE;
rx_time = (0:length(rx_corr)-1) / (DAC_RATE * spsym_rx / UPSAMPLE);
pn_ref = interp1(tx_time, pn_up, rx_time, 'linear', 0);
pn_ref(isnan(pn_ref)) = 0;

% Convolution‑based correlation (peak at index = start + len(ref) -1)
xc = conv(rx_corr, flip(pn_ref));
[peak_val, peak_idx] = max(abs(xc));
frame_start = peak_idx - length(pn_ref) + 1;
if frame_start < 1
    frame_start = 1;
end

% Normalised correlation (fixed 'end' bug)
seg_end = min(frame_start + length(pn_ref) - 1, length(rx_corr));
seg = rx_corr(frame_start : seg_end);
xcr_norm = peak_val / (norm(pn_ref) * norm(seg) + eps);
fprintf('[SYNC] Peak at sample %d, norm corr = %.3f\n', frame_start, xcr_norm);

if xcr_norm < 0.3
    fprintf('  WARNING: Sync weak. Check PN settings and amplitude.\n');
end

%% =========================================================
%  STEP 6: Extract symbols at fractional sample times
%% =========================================================
% Symbol centre positions (in samples)
first_center = frame_start + floor(spsym_rx/2);
sym_idx = first_center + (0:N_symbols_total-1) * spsym_rx;
% Clamp to valid range
sym_idx = max(1, min(sym_idx, length(rx_corr)));
% Interpolate values
rx_sym_full = interp1(1:length(rx_corr), rx_corr, sym_idx, 'linear', 0);

% Split into PN header and payload
rx_pn = rx_sym_full(1:PN_LEN);
rx_payload_sym = rx_sym_full(PN_LEN+1 : end);

%% =========================================================
%  STEP 7: Phase ambiguity resolution using PN header
%% =========================================================
pn_rx_bits = double(rx_pn > 0);
pn_tx_bits = pn;   % from metadata
if sum(pn_rx_bits == pn_tx_bits) < PN_LEN/2
    rx_payload_sym = -rx_payload_sym;
    fprintf('  Phase inversion detected and corrected.\n');
end

%% =========================================================
%  STEP 8: Hard decisions and channel decode
%% =========================================================
hard_bits = double(rx_payload_sym > 0);

switch MODE
    case 'bpsk_unc'
        rx_src = hard_bits;
    case 'bpsk_cod'
        rx_src = double(decode(hard_bits, 7, 4, 'hamming/binary'));
    case 'dbpsk_unc'
        rx_src = diff_decode(hard_bits);
    case 'dbpsk_cod'
        ham = double(decode(hard_bits, 7, 4, 'hamming/binary'));
        rx_src = diff_decode(ham);
    otherwise
        error('Unknown MODE: %s', MODE);
end

% Align lengths
L = min(length(rx_src), length(src_bits));
rx_src = rx_src(1:L);
ref = src_bits(1:L);

%% =========================================================
%  STEP 9: BER and audio reconstruction
%% =========================================================
n_errors = sum(rx_src ~= ref);
BER = n_errors / L;
fprintf('\n==============================\n');
fprintf('BER        : %.5f  (%d / %d bits)\n', BER, n_errors, L);
if BER > 0.45
    fprintf('NOTE: BER ~50%% – signal is random noise (hardware issue).\n');
elseif BER > 0.1
    fprintf('NOTE: Poor link quality. Increase TX amplitude.\n');
else
    fprintf('NOTE: Good link quality.\n');
end
fprintf('==============================\n');

% Reconstruct audio
rx_audio = bits_to_audio(rx_src(1:min(N_src, length(rx_src))));
audiowrite(sprintf('rx_audio_%s.wav', MODE), rx_audio, Fs_hw);

% Playback (skip if no audio device)
try
    fprintf('Playing original...\n');
    sound(audio_clip, Fs_hw);
    pause(length(audio_clip)/Fs_hw + 0.5);
    fprintf('Playing reconstructed...\n');
    sound(rx_audio, Fs_hw);
catch
    fprintf('(Audio playback skipped – no sound device)\n');
end

%% =========================================================
%  STEP 10: Save results and plots
%% =========================================================
result.MODE = MODE;
result.BER = BER;
result.n_errors = n_errors;
result.n_bits = L;
result.rx_sym = rx_payload_sym;
result.xcr_norm = xcr_norm;
save(sprintf('result_%s.mat', MODE), 'result');

% Constellation plot
figure('Name', 'Constellation');
scatter(rx_payload_sym(1:min(2000, end)), zeros(min(2000, length(rx_payload_sym)), 1), ...
    10, 'filled', 'MarkerFaceAlpha', 0.5);
title(sprintf('Constellation – %s (BER=%.4f)', MODE, BER));
xlabel('In-phase'); ylabel('Quadrature (dummy)'); grid on;
saveas(gcf, sprintf('constellation_%s.png', MODE));

% Sync correlation plot
figure('Name', 'Sync Correlation');
plot(abs(xc) / max(abs(xc)), 'k');
hold on;
stem(peak_idx, 1, 'r', 'LineWidth', 2);
xlabel('Lag (samples)'); ylabel('Normalised correlation');
title(sprintf('Sync Correlation (peak = %.3f)', xcr_norm));
grid on;
saveas(gcf, sprintf('sync_corr_%s.png', MODE));

fprintf('\nDone. Results saved.\n');

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================
function dec = diff_decode(d)
    d = double(d(:));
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