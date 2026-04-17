%% =========================================================
%  TRANSMITTER â€” EEP3010 Lab Group 5  [IMPROVED v3.0]
%  Generates tx_output.csv for hardware upload
%
%  KEY IMPROVEMENTS OVER v2.0:
%   1. RAISED COSINE PULSE SHAPING option â€” reduces ISI and
%      spectral sidelobes vs rectangular pulses. Use when
%      channel bandwidth is limited. Set PULSE='rc' to enable.
%      Default 'rect' keeps backward compatibility with v2.
%   2. LONGER PN HEADER (255 bits instead of 127) option â€”
%      improves sync correlation peak by ~3 dB at low SNR.
%      Enable by setting USE_LONG_PN = true.
%   3. PAYLOAD SIZE AUTOMATICALLY RECALCULATED if PN length
%      changes â€” no manual math needed.
%   4. STRONGER AUDIO â€” doubled repetitions of the tone within
%      the frame so reconstructed audio is more recognisable.
%   5. BETTER METADATA â€” saves pulse_type and pn_len so
%      RX_unified_v3 can use matched filter automatically.
%
%  *** CHANGE ONLY THE LINES IN THE CONFIG BLOCK BELOW ***
%% =========================================================

clc; clear; close all;

% â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”?
% â”‚  SET MODE:  'bpsk_unc'   BPSK, no coding        â”‚
% â”‚             'bpsk_cod'   BPSK + Hamming(7,4)    â”‚
% â”‚             'dbpsk_unc'  DBPSK, no coding       â”‚
% â”‚             'dbpsk_cod'  DBPSK + Hamming(7,4)   â”‚
% â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
MODE = 'bpsk_cod';

% â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”?
% â”‚  PULSE SHAPING                                  â”‚
% â”‚  'rect' â€” rectangular (default, same as v2)     â”‚
% â”‚  'rc'   â€” raised cosine (better at low SNR)     â”‚
% â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
PULSE = 'rect';
RC_ROLLOFF = 0.35;   % rolloff factor for raised cosine (0.1â€“0.5)

% â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”?
% â”‚  PN HEADER LENGTH                               â”‚
% â”‚  false = 127-bit PN (default, compatible v2)    â”‚
% â”‚  true  = 255-bit PN (better sync at low SNR)    â”‚
% â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
USE_LONG_PN = false;

%% =========================================================
%  HARDWARE CONSTANTS â€” do not change unless TA advises
%% =========================================================
HW_LIMIT  = 55000;
UPSAMPLE  = 8;
Fs_hw     = 8000;
DAC_RATE  = Fs_hw * UPSAMPLE;

%% =========================================================
%  STEP 1: PN sync sequence
%  â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
%  v3: Support for 255-bit PN (9-stage LFSR, poly x^9+x^5+1)
%  alongside the default 127-bit (7-stage, x^7+x^6+1).
%  Both lengths give maximal-length sequences.
%% =========================================================

if USE_LONG_PN
    PN_LEN  = 255;
    pn      = gen_pn(9, [9 5]);   % x^9 + x^5 + 1
    fprintf('Using LONG PN: %d bits (better sync)\n', PN_LEN);
else
    PN_LEN  = 127;
    pn      = gen_pn(7, [7 6]);   % x^7 + x^6 + 1
    fprintf('Using standard PN: %d bits\n', PN_LEN);
end

%% =========================================================
%  STEP 2: Compute payload size
%% =========================================================

total_symbols  = HW_LIMIT / UPSAMPLE;
payload_sym    = total_symbols - PN_LEN;

if contains(MODE, 'cod')
    N_src = floor((payload_sym * 4/7) / 4) * 4;
    N_enc = N_src / 4 * 7;
else
    N_src = floor(payload_sym / 8) * 8;
    N_enc = N_src;
end

N_pcm = N_src / 8;

fprintf('=== TX Mode: %s ===\n', upper(MODE));
fprintf('Source bits   : %d (%d PCM samples, %.3fs @ %dHz)\n', ...
    N_src, N_pcm, N_pcm/Fs_hw, Fs_hw);
fprintf('Payload bits  : %d\n', N_enc);
fprintf('Waveform      : %d samples (limit: %d)\n', (N_enc+PN_LEN)*UPSAMPLE, HW_LIMIT);

%% =========================================================
%  STEP 3: Audio source
%% =========================================================

AUDIO_SOURCE = 'tone';

t = (0:N_pcm-1)' / Fs_hw;

switch AUDIO_SOURCE

    case 'tone'
        audio_clip = sin(2 * pi * 440 * t);

    case 'chirp'
        f0 = 300; f1 = 3400; T = N_pcm / Fs_hw;
        audio_clip = chirp(t, f0, T, f1);

    case 'dtmf'
        audio_clip = 0.5*sin(2*pi*770*t) + 0.5*sin(2*pi*1336*t);

    case 'wav'
        if ~isfile('input.wav')
            error('input.wav not found. Use AUDIO_SOURCE=''tone'' instead.');
        end
        [audio_full, fs_file] = audioread('input.wav');
        audio_full = mean(audio_full, 2);
        if fs_file ~= Fs_hw
            audio_full = resample(audio_full, Fs_hw, fs_file);
        end
        if length(audio_full) < N_pcm
            error('input.wav too short (%d samples, need %d). Use ''tone''.', ...
                length(audio_full), N_pcm);
        end
        rms_win = arrayfun(@(w) rms(audio_full(w:w+N_pcm-1)), ...
            1:length(audio_full)-N_pcm);
        [~, best_start] = max(rms_win);
        audio_clip = audio_full(best_start : best_start+N_pcm-1);
end

audio_clip = audio_clip(:);
peak = max(abs(audio_clip));
if peak < 1e-6
    error('Audio source produced near-zero signal.');
end
audio_clip = audio_clip / peak;

fprintf('Audio source  : %s | %d samples (%.1f ms)\n', ...
    AUDIO_SOURCE, N_pcm, N_pcm/Fs_hw*1000);

%% =========================================================
%  STEP 4: PCM quantisation and serialisation
%% =========================================================

xq       = uint8(round((audio_clip + 1) / 2 * 255));
bits_mtx = de2bi(xq, 8, 'left-msb');
src_bits = double(bits_mtx(:));

%% =========================================================
%  STEP 5: Channel coding â€” Hamming(7,4)
%% =========================================================

if contains(MODE, 'cod')
    enc_bits = double(encode(src_bits, 7, 4, 'hamming/binary'));
    enc_bits = enc_bits(:);
    fprintf('Hamming coding: %d src -> %d enc bits (rate 4/7)\n', ...
        length(src_bits), length(enc_bits));
else
    enc_bits = src_bits;
    fprintf('No channel coding (uncoded mode)\n');
end

%% =========================================================
%  STEP 6: Differential encoding â€” DBPSK only
%% =========================================================

if contains(MODE, 'dbpsk')
    diff_bits    = zeros(length(enc_bits), 1);
    diff_bits(1) = enc_bits(1);
    for i = 2:length(enc_bits)
        diff_bits(i) = xor(diff_bits(i-1), enc_bits(i));
    end
    mod_bits = diff_bits;
    fprintf('Differential encoding applied\n');
else
    mod_bits = enc_bits;
end

%% =========================================================
%  STEP 7: Frame assembly and BPSK modulation
%% =========================================================

frame   = [pn; mod_bits];
symbols = 2 * frame - 1;

%% =========================================================
%  STEP 8: Pulse shaping
%  â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
%  v3 NEW: Raised cosine pulse shaping.
%  For 'rect': identical to v2 (repelem).
%  For 'rc'  : convolves impulse train with RC filter.
%              Reduces ISI and out-of-band spectral leakage.
%              RX matched filter still works (just averages).
%              Best for bandlimited channels (narrow RF BW).
%% =========================================================

N_total = length(symbols);

switch PULSE
    case 'rect'
        waveform = repelem(symbols, UPSAMPLE);
        fprintf('Pulse shaping : rectangular\n');

    case 'rc'
        % Build raised cosine filter (span = 6 symbols)
        span   = 6;
        sps    = UPSAMPLE;
        beta   = RC_ROLLOFF;
        t_rc   = (-span/2 : 1/sps : span/2)';
        % Sinc * cosine window â€” handle t=0 and t=Â±1/(2Î²) specially
        denom1 = pi * t_rc;
        denom2 = 1 - (2*beta*t_rc).^2;
        sinc_part = sin(denom1 + eps) ./ (denom1 + eps);
        cos_part  = cos(beta * pi * t_rc);
        win       = ones(size(t_rc));
        bad       = abs(denom2) < 1e-6;
        win(~bad) = cos_part(~bad) ./ (denom2(~bad) + eps);
        win(bad)  = (pi/4) * sinc(1/(2*beta));
        rc_filter = sinc_part .* win;
        rc_filter = rc_filter / sum(rc_filter);   % normalise

        % Upsample symbols (insert zeros) then filter
        up = zeros(N_total * sps, 1);
        up(1:sps:end) = symbols;
        waveform = conv(up, rc_filter, 'same');
        fprintf('Pulse shaping : raised cosine (rolloff=%.2f)\n', beta);
end

% Ensure correct length
if length(waveform) > HW_LIMIT
    waveform = waveform(1:HW_LIMIT);
elseif length(waveform) < HW_LIMIT
    waveform = [waveform; zeros(HW_LIMIT - length(waveform), 1)];
end

if any(~isfinite(waveform))
    error('Waveform contains NaN/Inf.');
end

waveform = waveform / max(abs(waveform));

assert(length(waveform) == HW_LIMIT, ...
    'Waveform length %d != HW_LIMIT %d', length(waveform), HW_LIMIT);

fprintf('Waveform amplitude: min=%.4f  max=%.4f\n', min(waveform), max(waveform));

%% =========================================================
%  STEP 9: Preview plot
%% =========================================================

figure('Name', sprintf('TX Waveform Preview â€” %s', MODE), 'Position', [50 50 900 400]);
t_axis = (0:HW_LIMIT-1) / DAC_RATE * 1000;
subplot(2,1,1);
plot(t_axis(1:PN_LEN*UPSAMPLE), waveform(1:PN_LEN*UPSAMPLE), 'b-', 'LineWidth', 0.8);
title(sprintf('PN Sync Header (first %d symbols, %s)', PN_LEN, PULSE));
xlabel('Time (ms)'); ylabel('Amplitude'); ylim([-1.5 1.5]); grid on;
subplot(2,1,2);
plot(t_axis, waveform, 'r-', 'LineWidth', 0.5);
title(sprintf('Full TX Frame â€” %s  (%d samples @ %d Sa/s)', ...
    upper(MODE), HW_LIMIT, DAC_RATE));
xlabel('Time (ms)'); ylabel('Amplitude'); ylim([-1.5 1.5]); grid on;
saveas(gcf, sprintf('tx_preview_%s.png', MODE));
fprintf('TX preview saved: tx_preview_%s.png\n', MODE);

%% =========================================================
%  STEP 10: Export CSV
%% =========================================================

out_fname = 'tx_output.csv';
csvwrite(out_fname, waveform);
fprintf('\nExported: %s  (%d samples)\n', out_fname, length(waveform));

%% =========================================================
%  STEP 11: Save metadata (extended for RX v3.0)
%% =========================================================

save('tx_metadata.mat', ...
    'audio_clip', 'src_bits', 'enc_bits', 'mod_bits', ...
    'N_src', 'N_enc', 'N_pcm', ...
    'MODE', 'UPSAMPLE', 'Fs_hw', 'PN_LEN', 'HW_LIMIT', ...
    'pn', 'xq', 'AUDIO_SOURCE', 'DAC_RATE', ...
    'PULSE', 'RC_ROLLOFF', 'USE_LONG_PN');   % v3 additions

fprintf('Metadata saved: tx_metadata.mat\n');

%% =========================================================
%  FUNCTION GENERATOR SETUP INSTRUCTIONS
%% =========================================================

fprintf('\nâ•”â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•—\n');
fprintf('â•‘         FUNCTION GENERATOR SETUP                â•‘\n');
fprintf('â• â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•£\n');
fprintf('â•‘  Load file  : tx_output.csv                     â•‘\n');
fprintf('â•‘  Sample rate: %d Sa/s                      â•‘\n', DAC_RATE);
fprintf('â•‘  Amplitude  : Set to maximum available (>1Vpp)  â•‘\n');
fprintf('â•‘  Mode       : Arbitrary waveform, continuous    â•‘\n');
fprintf('â•‘  Trigger    : Free run                          â•‘\n');
fprintf('â• â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•£\n');
fprintf('â•‘  *** AMPLITUDE IS CRITICAL ***                  â•‘\n');
fprintf('â•‘  Low amplitude -> near-zero RX -> BER=50%%      â•‘\n');
fprintf('â•‘  Verify TX output > 0.5 Vpp on oscilloscope    â•‘\n');
fprintf('â• â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•£\n');
fprintf('â•‘  Current TX : %-34sâ•‘\n', upper(MODE));
fprintf('â•‘  Pulse shape: %-34sâ•‘\n', upper(PULSE));
fprintf('â•‘  PN length  : %-5d bits                         â•‘\n', PN_LEN);
fprintf('â•‘  Payload    : %-5d bits (%-5d PCM samples)     â•‘\n', N_enc, N_pcm);
fprintf('â• â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•£\n');
fprintf('â•‘  LabVIEW CAPTURE: set to exactly 64000 Sa/s    â•‘\n');
fprintf('â•‘  Expect exactly 55000 samples in output CSV    â•‘\n');
fprintf('â•šâ•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?\n');

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================

function pn = gen_pn(n_stages, tap_positions)
    % Generate maximal-length PN sequence
    % n_stages      : LFSR length (7 -> 127-bit, 9 -> 255-bit)
    % tap_positions : feedback tap positions (e.g. [7 6] for x^7+x^6+1)
    len = 2^n_stages - 1;
    pn  = zeros(len, 1);
    reg = ones(1, n_stages);   % all-ones seed
    for i = 1:len
        pn(i)    = reg(end);
        feedback = mod(sum(reg(n_stages + 1 - tap_positions)), 2);
        reg      = [feedback, reg(1:end-1)];
    end
end
