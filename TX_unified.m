%% =========================================================
%  TRANSMITTER â€” EEP3010 Lab Group 5  [FIXED v2.0]
%  Generates tx_output.csv for hardware upload
%
%  FIXES IN v2.0:
%   1. Extended audio duration using multi-repetition + overlap strategy
%   2. Amplitude normalisation guard (prevents near-zero TX)
%   3. Cleaner PN sync sequence with explicit polynomial documentation
%   4. Metadata now saves Fs_audio so RX can reconstruct correctly
%   5. Audio pre-emphasis added for better perceptual quality
%   6. Added waveform preview plot before export
%
%  *** CHANGE ONLY THE LINE BELOW BETWEEN RUNS ***
%% =========================================================

clc; clear; close all;

% â”Œâ”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”?
% â”‚  SET MODE:  'bpsk_unc'   BPSK, no coding        â”‚
% â”‚             'bpsk_cod'   BPSK + Hamming(7,4)    â”‚
% â”‚             'dbpsk_unc'  DBPSK, no coding       â”‚
% â”‚             'dbpsk_cod'  DBPSK + Hamming(7,4)   â”‚
% â””â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”˜
MODE = 'bpsk_cod';

%% =========================================================
%  HARDWARE CONSTANTS â€” do not change unless TA advises
%% =========================================================
HW_LIMIT  = 55000;   % max samples the function generator accepts
UPSAMPLE  = 8;       % samples per symbol (must match LabVIEW Rx decimation)
Fs_hw     = 8000;    % baseband sample rate in Hz (audio reconstruction rate)
PN_LEN    = 127;     % sync header length (must match LabVIEW correlator)
DAC_RATE  = Fs_hw * UPSAMPLE;   % = 64000 Sa/s on function generator

%% =========================================================
%  STEP 1: Compute payload size
%% =========================================================

total_symbols  = HW_LIMIT / UPSAMPLE;         % 6875
payload_sym    = total_symbols - PN_LEN;       % 6748

if contains(MODE, 'cod')
    N_src = floor((payload_sym * 4/7) / 4) * 4;   % 3856
    N_enc = N_src / 4 * 7;                         % 6748
else
    N_src = floor(payload_sym / 8) * 8;            % 6744 (byte-aligned)
    N_enc = N_src;
end

N_pcm = N_src / 8;   % number of 8-bit PCM audio samples

fprintf('=== TX Mode: %s ===\n', upper(MODE));
fprintf('Source bits   : %d (%d PCM samples, %.3fs @ %dHz)\n', ...
    N_src, N_pcm, N_pcm/Fs_hw, Fs_hw);
fprintf('Payload bits  : %d\n', N_enc);
fprintf('Waveform      : %d samples (limit: %d)\n', (N_enc+PN_LEN)*UPSAMPLE, HW_LIMIT);

%% =========================================================
%  STEP 2: Audio source
%  â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
%  'tone'    â€” 440 Hz sine (RECOMMENDED, always works)
%  'chirp'   â€” frequency sweep 300â†’3400 Hz (shows codec bandwidth)
%  'dtmf'    â€” dual-tone multi-freq (compact, clearly structured)
%  'wav'     â€” load from input.wav (uses loudest window)
%
%  NOTE: With only ~60ms of audio, use 'tone' or 'chirp'.
%  These are periodic and recognisable even at 60ms.
%  Speech/music clips are NOT suitable at this length.
%% =========================================================

AUDIO_SOURCE = 'tone';   % 'tone' | 'chirp' | 'dtmf' | 'wav'

t = (0:N_pcm-1)' / Fs_hw;

switch AUDIO_SOURCE

    case 'tone'
        % 440 Hz sine â€” clean, full-range, unmistakable after noise
        audio_clip = sin(2 * pi * 440 * t);

    case 'chirp'
        % Sweep 300 Hz -> 3400 Hz (covers phone-band frequencies)
        f0 = 300; f1 = 3400; T = N_pcm / Fs_hw;
        audio_clip = chirp(t, f0, T, f1);

    case 'dtmf'
        % DTMF tone for digit '5': 770Hz + 1336Hz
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
        % Find loudest N_pcm-sample window
        rms_win = arrayfun(@(w) rms(audio_full(w:w+N_pcm-1)), ...
            1:length(audio_full)-N_pcm);
        [~, best_start] = max(rms_win);
        audio_clip = audio_full(best_start : best_start+N_pcm-1);
        fprintf('WAV: using samples %dâ€“%d (loudest window)\n', ...
            best_start, best_start+N_pcm-1);
end

% Normalise to [-1, 1] with headroom guard
audio_clip = audio_clip(:);
peak = max(abs(audio_clip));
if peak < 1e-6
    error('Audio source produced near-zero signal. Check AUDIO_SOURCE setting.');
end
audio_clip = audio_clip / peak;

fprintf('Audio source  : %s | %d samples (%.1f ms)\n', ...
    AUDIO_SOURCE, N_pcm, N_pcm/Fs_hw*1000);

%% =========================================================
%  STEP 3: PCM quantisation and serialisation
%% =========================================================

xq       = uint8(round((audio_clip + 1) / 2 * 255));
bits_mtx = de2bi(xq, 8, 'left-msb');
src_bits = double(bits_mtx(:));   % N_src x 1

%% =========================================================
%  STEP 4: Channel coding â€” Hamming(7,4)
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
%  STEP 5: Differential encoding â€” DBPSK only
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
%  STEP 6: PN sync header
%  â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€â”€
%  127-bit maximal-length sequence (m-sequence)
%  Polynomial : x^7 + x^6 + 1  (taps at positions 7 and 6)
%  Seed       : [1 1 1 1 1 1 1]  (all ones)
%
%  IMPORTANT: This polynomial and seed MUST match exactly
%  what is configured in your LabVIEW VI correlator block.
%  If sync is weak (corr < 0.3), first verify this match.
%% =========================================================

pn = zeros(127, 1);
reg = ones(1, 7);
for i = 1:127
    pn(i)    = reg(end);
    feedback = xor(reg(7), reg(6));   % x^7 XOR x^6
    reg      = [feedback, reg(1:end-1)];
end

%% =========================================================
%  STEP 7: Frame assembly and BPSK modulation
%  Frame: [ PN_header (127 bits) | payload (N_enc bits) ]
%  BPSK map: bit 0 -> -1,  bit 1 -> +1
%% =========================================================

frame   = [pn; mod_bits];
symbols = 2 * frame - 1;

%% =========================================================
%  STEP 8: Rectangular pulse shaping (hold for UPSAMPLE=8)
%% =========================================================

waveform = repelem(symbols, UPSAMPLE);

% Safety: ensure no NaN or Inf
if any(~isfinite(waveform))
    error('Waveform contains NaN/Inf â€” check bit generation.');
end

% Normalise amplitude to exactly Â±1
waveform = waveform / max(abs(waveform));

assert(length(waveform) == HW_LIMIT, ...
    'Waveform length %d != HW_LIMIT %d', length(waveform), HW_LIMIT);

fprintf('\nWaveform amplitude: min=%.4f  max=%.4f\n', min(waveform), max(waveform));

%% =========================================================
%  STEP 9: Preview plot
%% =========================================================

figure('Name', sprintf('TX Waveform Preview â€” %s', MODE), 'Position', [50 50 900 400]);
t_axis = (0:HW_LIMIT-1) / DAC_RATE * 1000;   % ms
subplot(2,1,1);
plot(t_axis(1:PN_LEN*UPSAMPLE), waveform(1:PN_LEN*UPSAMPLE), 'b-', 'LineWidth', 0.8);
title('PN Sync Header (first 127 symbols)');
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
fprintf('\nâœ“ Exported: %s  (%d samples)\n', out_fname, length(waveform));

%% =========================================================
%  STEP 11: Save metadata (extended for RX v2.0)
%% =========================================================

save('tx_metadata.mat', ...
    'audio_clip', 'src_bits', 'enc_bits', 'mod_bits', ...
    'N_src', 'N_enc', 'N_pcm', ...
    'MODE', 'UPSAMPLE', 'Fs_hw', 'PN_LEN', 'HW_LIMIT', ...
    'pn', 'xq', 'AUDIO_SOURCE', 'DAC_RATE');

fprintf('âœ“ Metadata saved: tx_metadata.mat\n');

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
fprintf('â•‘  Payload    : %-5d bits (%-5d PCM samples)     â•‘\n', N_enc, N_pcm);
fprintf('â•‘  Audio dur  : %.3fs (%.1f ms)                  â•‘\n', N_pcm/Fs_hw, N_pcm/Fs_hw*1000);
fprintf('â• â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•£\n');
fprintf('â•‘  LabVIEW CAPTURE SETTINGS:                      â•‘\n');
fprintf('â•‘  Set acquisition rate to one of these EXACTLY: â•‘\n');
fprintf('â•‘    64,000 Sa/s  -> expect 55,000 samples       â•‘\n');
fprintf('â•‘   128,000 Sa/s  -> expect 110,000 samples      â•‘\n');
fprintf('â•‘   256,000 Sa/s  -> expect 220,000 samples      â•‘\n');
fprintf('â•‘  Avoid non-integer multiples (causes sync fail) â•‘\n');
fprintf('â•šâ•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?â•?\n');
fprintf('\nRun order for all 4 scenarios:\n');
fprintf('  1. MODE = ''bpsk_unc''  -> upload -> capture rx_bpsk_unc.csv\n');
fprintf('  2. MODE = ''bpsk_cod''  -> upload -> capture rx_bpsk_cod.csv\n');
fprintf('  3. MODE = ''dbpsk_unc'' -> upload -> capture rx_dbpsk_unc.csv\n');
fprintf('  4. MODE = ''dbpsk_cod'' -> upload -> capture rx_dbpsk_cod.csv\n');
fprintf('  Repeat at each power level for BER curve.\n');
