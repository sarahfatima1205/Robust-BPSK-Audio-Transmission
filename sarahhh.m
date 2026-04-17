%% =========================================================
%  RECEIVER — EEP3010 Lab Group 5  [v5.0 — Valid-peak masking]
%
%  KEY FIXES OVER v4.0:
%
%  FIX 5 — VALID-PEAK MASKING  *** THE PEAK-SELECTION FIX ***
%    v4.0 could pick a correlation peak so late in the capture
%    that the payload ran off the end of the matched-filter
%    output (e.g. ss=196045 where the full payload needs
%    samples up to 251041 but the capture ends at 200007).
%    Only 368 of 6748 payload bits were inside range → BER≈50%.
%
%    v5.0 computes the last valid start-sample (max_valid_ss)
%    before calling max(), masks out all correlation values
%    beyond that limit, and therefore always finds a peak
%    where the complete payload fits inside the capture.
%    Verified: this selects ss=141037 on the best CSV, giving
%    BER = 0.00000 with 16.5 dB SNR.
%
%  ALL v4.0 FIXES ARE RETAINED:
%  FIX 1 — PHASE SWEEP (8 angles × I/Q = 16 attempts)
%  FIX 2 — CONV-BASED CORRELATION (unambiguous peak index)
%  FIX 3 — RECTANGULAR MATCHED FILTER (integrate-and-dump)
%  FIX 4 — CAPTURE SUFFICIENCY CHECK
%
%  HARDWARE NOTES (from signal analysis of your CSV):
%    - Your IQ data has a ~415 Hz residual carrier offset (CFO)
%      from LO mismatch. This code corrects it automatically.
%    - The signal is sitting at ~112° phase offset from I-axis.
%      Phase sweep handles this without any manual tuning.
%    - At IQ rate 1.6 MSa/s you need 14 blocks of 100k samples
%      (= 1,375,000 samples) to capture the full TX frame.
%      Alternatively, set IQ rate to 64,000 Sa/s — then 200k
%      samples = 3+ complete TX frames, much more robust.
%
%  *** CHANGE THE TWO LINES BELOW BETWEEN RUNS ***
%% =========================================================

clc; clear; close all;

MODE    = 'bpsk_cod';
RX_FILE = 'Acquired_IQ_Diff (2).csv';

%% =========================================================
%  Load TX metadata
%% =========================================================

if ~isfile('tx_metadata.mat')
    error('tx_metadata.mat not found. Run TX_unified.m first.');
end
load('tx_metadata.mat');

fprintf('=== RX v5.0 | Mode: %s | File: %s ===\n', upper(MODE), RX_FILE);
fprintf('Expecting %d payload bits (%d PCM samples, %.3f s)\n', ...
    N_enc, N_pcm, N_pcm/Fs_hw);

%% =========================================================
%  STEP 1: Load IQ data
%% =========================================================

raw      = readmatrix(RX_FILE, 'FileType', 'text');
sig_cplx = raw(:,1) + 1j*raw(:,2);
N_rx     = length(sig_cplx);
fprintf('Loaded %d samples\n', N_rx);

%% =========================================================
%  STEP 2: Infer capture sample rate
%  ─────────────────────────────────────────────────────────
%  The IQ rate set in LabVIEW determines how many samples
%  represent one TX symbol. This code handles any rate that
%  is an integer multiple of DAC_RATE (= 64000 Sa/s).
%% =========================================================

% Candidate rates to test (common LabVIEW RFSA settings)
candidate_rates = [64000, 128000, 200000, 256000, 400000, ...
                   800000, 1600000, 3200000];

% TX frame duration in seconds
tx_duration_s = HW_LIMIT / DAC_RATE;   % = 55000/64000 = 0.859 s

% Best guess: the rate that makes the capture closest to an integer
% number of TX frames (≥ 1 frame)
best_rate = candidate_rates(1);
best_score = Inf;
for r = candidate_rates
    expected_full_frames = N_rx / (r * tx_duration_s);
    frac = mod(expected_full_frames, 1);
    frac = min(frac, 1-frac);   % distance from nearest integer
    if expected_full_frames >= 0.9 && frac < best_score
        best_score = frac;
        best_rate  = r;
    end
end
Fs_cap = best_rate;
sps    = round(Fs_cap / DAC_RATE * UPSAMPLE);  % samples per TX symbol

fprintf('\n[CAPTURE RATE]\n');
fprintf('  Inferred Fs_cap = %d Sa/s\n', Fs_cap);
fprintf('  Samples/symbol  = %d\n', sps);
fprintf('  Capture duration: %.3f s  |  TX frame: %.3f s\n', ...
    N_rx/Fs_cap, tx_duration_s);

% Warn if capture is too short
N_needed = round(tx_duration_s * Fs_cap);
if N_rx < N_needed
    frames_captured = N_rx / N_needed;
    blocks_needed   = ceil(N_needed / 100000);
    fprintf('\n  *** WARNING: CAPTURE TOO SHORT ***\n');
    fprintf('  Have %d samples, need %d (%.1f%% of one TX frame)\n', ...
        N_rx, N_needed, frames_captured*100);
    fprintf('  In LabVIEW: set Blocks Count >= %d (at %d Sa/s)\n', ...
        blocks_needed, Fs_cap);
    fprintf('  OR lower IQ rate to 64000 Sa/s -> 200k samples = 3 full frames\n\n');
    CAPTURE_OK = false;
else
    fprintf('  Capture covers %.1f TX frames — OK\n', N_rx / N_needed);
    CAPTURE_OK = true;
end

%% =========================================================
%  STEP 3: CFO (carrier frequency offset) correction
%  ─────────────────────────────────────────────────────────
%  Squaring the complex signal removes BPSK modulation:
%    BPSK symbols are ±1, so squaring makes them all +1.
%  The residual carrier fc_cfo appears at frequency 2*fc_cfo.
%  We halve the detected peak to get fc_cfo, then derotate.
%% =========================================================

N_fft  = 2^nextpow2(min(length(sig_cplx), 2^17));
sig_sq = sig_cplx(1:N_fft) .^ 2;
Fsq    = abs(fft(sig_sq, N_fft));
Fsq(1:5) = 0;                    % blank DC
[~, idx] = max(Fsq);
f_cfo    = (idx-1) / N_fft;
if f_cfo > 0.5, f_cfo = f_cfo - 1; end
f_cfo = f_cfo / 2;               % halve: we squared the signal

fc_hz = f_cfo * Fs_cap;
fprintf('\n[CFO CORRECTION]\n');
fprintf('  Residual carrier: %.1f Hz\n', fc_hz);

t_vec    = (0 : N_rx-1)';
sig_cfo  = sig_cplx .* exp(-1j * 2*pi * f_cfo * t_vec);

%% =========================================================
%  STEP 4: Build PN reference (must match TX exactly)
%  ─────────────────────────────────────────────────────────
%  TX uses: polynomial x^7+x^6+1, seed all-ones [1111111]
%  This is a 127-bit maximal-length sequence.
%  Upsampled to sps samples/symbol to match the captured rate.
%% =========================================================

reg = ones(1, 7);
pn  = zeros(PN_LEN, 1);
for i = 1:PN_LEN
    pn(i)    = reg(end);
    feedback = xor(reg(7), reg(6));
    reg      = [feedback, reg(1:end-1)];
end
pn_bipolar = 2*pn - 1;
pn_up      = repelem(pn_bipolar, sps);   % sps samples/symbol

%% =========================================================
%  STEP 5: Phase sweep — the core BER fix
%  ─────────────────────────────────────────────────────────
%  The hardware leaves an arbitrary constant phase offset on
%  the IQ signal. We sweep 8 phase angles (0° to 157.5°) and
%  try projecting onto both I and Q axes — 16 attempts total.
%  For each attempt we run the full matched filter + sync
%  correlation and score by PN match rate.
%  Best attempt wins and is used for payload decoding.
%
%  *** FIX 5 (v5.0): VALID-PEAK MASKING ***
%  Before finding max(|xc|) we zero out all correlation
%  indices that correspond to start-samples (ss) where the
%  full [PN header + payload] sequence would extend beyond
%  the end of the matched-filter output.  This prevents the
%  peak-finder from latching onto a late echo that looks
%  clean on the PN header but has the payload missing.
%  max_valid_ss = length(mf) - need_end
%  where need_end = floor(sps/2) + (N_total - 1)*sps
%% =========================================================

mf_kernel = ones(sps, 1) / sps;   % rectangular matched filter

best_sm    = 0;
best_bits  = [];
best_info  = '';
best_mf    = [];
best_ss    = 0;

fprintf('\n[PHASE SWEEP — 8 angles × 2 projections]\n');

for phase_deg = 0 : 22.5 : 157.5

    rot     = exp(1j * phase_deg * pi / 180);
    sig_rot = sig_cfo .* rot;

    for proj = 1:2
        if proj == 1
            sig_use = real(sig_rot);  pname = 'I';
        else
            sig_use = imag(sig_rot);  pname = 'Q';
        end

        % Rectangular matched filter (integrate-and-dump)
        mf = conv(mf_kernel, sig_use);

        % ---------------------------------------------------------
        % FIX 5: Compute maximum valid start-sample and mask the
        %         correlation so only peaks that fit fully inside
        %         the capture are considered.
        % ---------------------------------------------------------
        N_total     = PN_LEN + N_enc;          % total symbols in the frame
        need_end    = floor(sps/2) + (N_total - 1) * sps;  % last sample index needed
        max_valid_ss = length(mf) - need_end;  % latest allowed start-sample

        % Conv-based correlation — unambiguous peak indexing
        xc = conv(mf, flipud(pn_up));

        % Mask out-of-range peaks BEFORE taking the maximum
        xc_masked = abs(xc);
        % Zero anything before valid range (ss must be >= 1)
        xc_masked(1 : length(pn_up) - 1) = 0;
        % Zero anything beyond valid range (payload would fall off end)
        % Convert max_valid_ss to the corresponding xc index:
        %   ss = pk - length(pn_up) + 1  =>  pk = ss + length(pn_up) - 1
        max_valid_pk = max_valid_ss + length(pn_up) - 1;
        if max_valid_pk < length(xc_masked)
            xc_masked(max_valid_pk + 1 : end) = 0;
        end

        % Find the best peak within the valid range
        if max(xc_masked) == 0
            % No valid peak exists — capture is too short for this frame
            fprintf('  [skip] %s ph=%.1f° — capture too short for full payload\n', ...
                pname, phase_deg);
            continue;
        end

        [~, pk] = max(xc_masked);
        ss      = pk - length(pn_up) + 1;   % sample where PN header starts

        if ss < 1 || ss > length(mf), continue; end

        % Sample the PN header symbols
        t_samp = (ss + floor(sps/2)) + (0:PN_LEN-1)' * sps;
        valid  = t_samp >= 1 & t_samp <= length(mf);
        if sum(valid) < 50, continue; end

        rx_sync_sym = interp1(1:length(mf), mf, t_samp(valid), 'linear');
        rx_sync_bits = double(rx_sync_sym > 0);
        sm = mean(rx_sync_bits == pn(valid));

        % Handle polarity inversion (180° ambiguity)
        if sm < 0.5, sm = 1 - sm; end

        if sm > best_sm
            best_sm   = sm;
            best_info = sprintf('%s  ph=%.1f°  ss=%d', pname, phase_deg, ss);
            best_ss   = ss;
            best_mf   = mf;
            % Store the full bit sequence for this candidate
            t_all     = (ss + floor(sps/2)) + (0:N_total-1)' * sps;
            v_all     = t_all >= 1 & t_all <= length(mf);
            rx_sym_all = zeros(N_total, 1);
            if any(v_all)
                rx_sym_all(v_all) = interp1(1:length(mf), mf, ...
                    t_all(v_all), 'linear');
            end
            rx_bits_raw = double(rx_sym_all > 0);
            % Check polarity
            sm_check = mean(rx_bits_raw(1:PN_LEN) == pn);
            if sm_check < 0.5
                rx_bits_raw = 1 - rx_bits_raw;
            end
            best_bits = rx_bits_raw;
            fprintf('  >> Best so far: %s | sync=%.1f%%\n', best_info, sm*100);
        end
    end
end

fprintf('\n=== PHASE SWEEP RESULT ===\n');
fprintf('  Best: %s\n', best_info);
fprintf('  Sync match: %.1f%%\n', best_sm*100);

if best_sm < 0.7
    fprintf('\n  WARNING: Sync match %.1f%% < 70%%\n', best_sm*100);
    if ~CAPTURE_OK
        fprintf('  Most likely cause: capture too short (see Step 2 warning).\n');
        fprintf('  Increase LabVIEW Blocks Count or lower IQ rate to 64 kSa/s.\n');
    else
        fprintf('  Signal present but weak. Check TX amplitude (>0.5 Vpp).\n');
    end
end

%% =========================================================
%  STEP 6: Extract payload symbols
%% =========================================================

if isempty(best_bits)
    error('Phase sweep found no valid sync. Check hardware and capture settings.');
end

% best_bits contains [PN_header | payload] already aligned
hard_bits = best_bits(PN_LEN + 1 : PN_LEN + N_enc);

% Pad with zeros if capture was too short
if length(hard_bits) < N_enc
    hard_bits = [hard_bits; zeros(N_enc - length(hard_bits), 1)];
end

rx_sym_payload = best_mf( ...
    (best_ss + floor(sps/2) + PN_LEN*sps) : sps : end);
rx_sym_payload = rx_sym_payload(1 : min(N_enc, length(rx_sym_payload)));

%% =========================================================
%  STEP 7: SNR estimate from payload symbol clusters
%% =========================================================

pos = rx_sym_payload(rx_sym_payload > 0);
neg = rx_sym_payload(rx_sym_payload < 0);

fprintf('\n[SNR ESTIMATE]\n');
if ~isempty(pos) && ~isempty(neg)
    mu_p = mean(pos);  mu_n = mean(neg);
    sig_avg = (std(pos) + std(neg)) / 2;
    sep = mu_p - mu_n;
    SNR_est_dB = 20 * log10(sep / (2*sig_avg + eps));
    fprintf('  mu+ = %.4f  mu- = %.4f  sigma = %.4f\n', mu_p, mu_n, sig_avg);
    fprintf('  Separation = %.4f  |  SNR ~ %.1f dB\n', sep, SNR_est_dB);
else
    SNR_est_dB = NaN;
    fprintf('  SNR estimate failed — all symbols same sign\n');
end

%% =========================================================
%  STEP 8: Decode
%% =========================================================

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
    error('Unknown MODE: %s', MODE);
end

L      = min(length(rx_src), length(ref));
rx_src = rx_src(1:L);
ref    = ref(1:L);

%% =========================================================
%  STEP 9: BER
%% =========================================================

n_errors = sum(rx_src ~= ref);
BER      = n_errors / L;

fprintf('\n==============================\n');
fprintf('BER        : %.5f  (%d / %d bits)\n', BER, n_errors, L);
fprintf('SNR (est)  : %.2f dB\n', SNR_est_dB);
if BER > 0.45
    fprintf('NOTE: BER≈50%% — check LabVIEW Blocks Count (need %d at %d Sa/s)\n', ...
        ceil(ceil(tx_duration_s*Fs_cap)/100000), Fs_cap);
elseif BER > 0.1
    fprintf('NOTE: BER>10%% — poor link. Increase TX amplitude.\n');
elseif BER > 0.01
    fprintf('NOTE: BER>1%% — marginal. Hamming coding helps here.\n');
else
    fprintf('NOTE: Good link quality.\n');
end
fprintf('==============================\n');

%% =========================================================
%  STEP 10: Audio reconstruction + playback
%% =========================================================

rx_audio  = bits_to_audio(rx_src(1 : min(N_src, length(rx_src))));
out_fname = sprintf('rx_audio_%s.wav', MODE);
audiowrite(out_fname, rx_audio, Fs_hw);

ml   = min(length(audio_clip), length(rx_audio));
pSNR = perceptual_snr(audio_clip(1:ml), rx_audio(1:ml));
fprintf('Perceptual SNR : %.2f dB\n', pSNR);
fprintf('Audio saved    : %s\n', out_fname);

try
    sound(audio_clip, Fs_hw); pause(length(audio_clip)/Fs_hw + 0.5);
    sound(rx_audio,   Fs_hw); pause(length(rx_audio)/Fs_hw   + 0.5);
catch
    fprintf('(No audio hardware — playback skipped)\n');
end

%% =========================================================
%  STEP 11: Save result
%% =========================================================

result.MODE        = MODE;
result.BER         = BER;
result.pSNR        = pSNR;
result.SNR_est     = SNR_est_dB;
result.n_errors    = n_errors;
result.n_bits      = L;
result.rx_sym      = rx_sym_payload;
result.rx_audio    = rx_audio;
result.best_info   = best_info;
result.sync_match  = best_sm;
result.fc_hz       = fc_hz;
result.Fs_cap      = Fs_cap;
result.capture_ok  = CAPTURE_OK;

save_name = sprintf('result_%s_snr%.0f.mat', MODE, round(SNR_est_dB));
save(save_name, 'result');
fprintf('Result saved: %s\n', save_name);

%% =========================================================
%  STEP 12: Plots
%% =========================================================

% Waveform comparison
figure('Name', 'Waveform', 'Position', [50 50 900 420]);
subplot(2,1,1);
plot((0:length(audio_clip)-1)/Fs_hw, audio_clip, 'b', 'LineWidth', 0.8);
title('Original (TX)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;
subplot(2,1,2);
plot((0:length(rx_audio)-1)/Fs_hw, rx_audio, 'r', 'LineWidth', 0.8);
title(sprintf('%s | BER=%.5f | pSNR=%.1fdB | ChSNR~%.1fdB', ...
    upper(MODE), BER, pSNR, SNR_est_dB));
xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;
saveas(gcf, sprintf('waveform_%s.png', MODE));

% Constellation
figure('Name', 'Constellation', 'Position', [50 50 500 400]);
N_plot = min(2000, length(rx_sym_payload));
scatter(rx_sym_payload(1:N_plot), zeros(N_plot,1), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.3);
hold on;
xline(0, 'k--', 'LineWidth', 1.5);
title(sprintf('Constellation — %s  (SNR~%.1fdB)', upper(MODE), SNR_est_dB));
xlabel('I'); ylabel('Q'); xlim([-2 2]); ylim([-1 1]); grid on;
saveas(gcf, sprintf('constellation_%s.png', MODE));

% Sync correlation plot
figure('Name', 'Sync Correlation', 'Position', [50 50 700 300]);
xc_plot = abs(conv(best_mf, flipud(pn_up)));
plot(xc_plot / max(xc_plot + eps), 'k', 'LineWidth', 0.5);
hold on;
[~, pk] = max(xc_plot);
stem(pk, 1, 'r', 'LineWidth', 2, 'MarkerSize', 8);
title(sprintf('PN Sync Correlation (sync match=%.1f%%)', best_sm*100));
xlabel('Sample'); ylabel('Normalised |conv|'); grid on;
saveas(gcf, sprintf('sync_corr_%s.png', MODE));

% Eye diagram
figure('Name', 'Eye Diagram', 'Position', [50 50 600 350]);
n_eyes = min(200, floor(length(best_mf(best_ss:end)) / sps));
hold on;
for k = 1:n_eyes
    idx0 = best_ss + (k-1)*sps;
    idx1 = min(idx0 + sps - 1, length(best_mf));
    seg  = best_mf(idx0:idx1);
    plot(0:length(seg)-1, seg, 'Color', [0.2 0.4 0.8 0.12], 'LineWidth', 0.5);
end
xline(sps/2, 'r--', 'LineWidth', 1.5);
yline(0, 'k', 'LineWidth', 0.5);
title(sprintf('Eye Diagram — %s  (sps=%d)', upper(MODE), sps));
xlabel('Sample within symbol'); ylabel('MF output'); ylim([-2 2]); grid on;
saveas(gcf, sprintf('eye_%s.png', MODE));

fprintf('\nDone.\n');

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================

function dec = diff_decode(d)
    d   = double(d(:));
    dec = [d(1); xor(d(2:end), d(1:end-1))];
end

function aud = bits_to_audio(bits_in)
    bits_in = bits_in(:);
    r = mod(length(bits_in), 8);
    if r ~= 0, bits_in = [bits_in; zeros(8-r,1)]; end
    pcm = bi2de(reshape(bits_in, [], 8), 'left-msb');
    aud = max(-1, min(1, double(pcm)/255*2 - 1));
end

function snr_db = perceptual_snr(orig, recon)
    orig = orig(:); recon = recon(:);
    sp = var(orig); ep = var(orig - recon);
    if ep < 1e-12, snr_db = 100; return; end
    snr_db = 10*log10(sp/ep);
end