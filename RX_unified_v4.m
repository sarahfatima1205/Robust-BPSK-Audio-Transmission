%% =========================================================
%  RECEIVER — EEP3010 Lab Group 5  [v5.0 — FIXED]
%
%  ROOT CAUSE OF ALL PREVIOUS BER=50% ISSUES:
%
%  The LabVIEW RFSA IQ rate = 64,000 Sa/s = DAC_RATE
%  This means sps = 8 (same as TX). Previous versions were
%  guessing Fs_cap = 200k–1.6M Sa/s → sps = 25–200, which
%  smeared the matched filter output to near-zero.
%
%  ADDITIONAL FIX: Multi-peak search
%  With 200k samples at 64kSa/s = 3.64 TX frames in the file.
%  The strongest correlation peak is often the LAST frame,
%  which runs off the end of the file. This version finds all
%  valid peaks and picks the best one that fits completely.
%
%  *** CHANGE THE TWO LINES BELOW BETWEEN RUNS ***
%% =========================================================

clc; clear; close all;

MODE    = 'bpsk_cod';
RX_FILE = 'Acquired_IQ_Diff (2).csv';

%% Load TX metadata
if ~isfile('tx_metadata.mat')
    error('tx_metadata.mat not found. Run TX_unified.m first.');
end
load('tx_metadata.mat');

fprintf('=== RX v5.0 | Mode: %s | File: %s ===\n', upper(MODE), RX_FILE);

%% STEP 1: Load IQ data
raw      = readmatrix(RX_FILE, 'FileType', 'text');
sig_cplx = raw(:,1) + 1j*raw(:,2);
N_rx     = length(sig_cplx);
fprintf('Loaded %d samples\n', N_rx);

%% STEP 2: Set capture rate
% LabVIEW IQ rate = DAC_RATE = 64,000 Sa/s (confirmed from hardware)
% sps = UPSAMPLE = 8 (same as TX, no resampling needed)
Fs_cap = DAC_RATE;   % = 64000 Sa/s
sps    = UPSAMPLE;   % = 8

tx_duration_s = HW_LIMIT / DAC_RATE;  % 0.859 s
N_frame       = HW_LIMIT;             % 55000 samples per TX frame

fprintf('\n[CAPTURE RATE]\n');
fprintf('  Fs_cap = %d Sa/s  |  sps = %d\n', Fs_cap, sps);
fprintf('  Capture: %d samples = %.2f TX frames\n', N_rx, N_rx/N_frame);

%% STEP 3: CFO correction
N_fft  = 2^nextpow2(min(N_rx, 2^17));
sig_sq = sig_cplx(1:N_fft) .^ 2;
Fsq    = abs(fft(sig_sq, N_fft));
Fsq(1:5) = 0;
[~, idx] = max(Fsq);
f_cfo    = (idx-1) / N_fft;
if f_cfo > 0.5, f_cfo = f_cfo - 1; end
f_cfo = f_cfo / 2;

fc_hz = f_cfo * Fs_cap;
fprintf('\n[CFO CORRECTION]\n');
fprintf('  Residual carrier: %.2f Hz\n', fc_hz);

t_vec   = (0 : N_rx-1)';
sig_cfo = sig_cplx .* exp(-1j * 2*pi * f_cfo * t_vec);

%% STEP 4: Build PN reference (must match TX exactly)
reg = ones(1, 7);
pn  = zeros(PN_LEN, 1);
for i = 1:PN_LEN
    pn(i)    = reg(end);
    feedback = xor(reg(7), reg(6));
    reg      = [feedback, reg(1:end-1)];
end
pn_bipolar = 2*pn - 1;
pn_up      = repelem(pn_bipolar, sps);

%% STEP 5: Phase sweep (8 angles × 2 projections = 16 attempts)
mf_kernel  = ones(sps, 1) / sps;
packet_len = (PN_LEN + N_enc) * sps;  % full packet in samples

best_sm   = 0;
best_bits = [];
best_info = '';
best_mf   = [];
best_ss   = 0;

fprintf('\n[PHASE SWEEP]\n');

for phase_deg = 0 : 22.5 : 157.5
    rot     = exp(1j * phase_deg * pi / 180);
    sig_rot = sig_cfo .* rot;

    for proj = 1:2
        if proj == 1, sig_use = real(sig_rot); pname = 'I';
        else,         sig_use = imag(sig_rot); pname = 'Q'; end

        mf = conv(mf_kernel, sig_use);

        % Full correlation — find ALL peaks, not just the maximum
        xc     = conv(mf, flipud(pn_up));
        xc_abs = abs(xc);
        xc_norm = xc_abs / (max(xc_abs) + eps);

        % Find peaks above 40% of max with minimum separation of 0.8 frames
        [~, all_pks] = findpeaks(xc_norm, ...
            'MinPeakHeight',    0.40, ...
            'MinPeakDistance',  round(0.8 * N_frame));

        for pk = all_pks(:)'
            ss = pk - length(pn_up) + 1;

            % Skip if packet runs off end of file
            if ss < 1 || (ss + packet_len - 1) > length(mf), continue; end

            % Sample PN header
            t_pn  = (ss + floor(sps/2)) + (0:PN_LEN-1)' * sps;
            v_pn  = t_pn >= 1 & t_pn <= length(mf);
            if sum(v_pn) < 80, continue; end

            rx_sync = interp1(1:length(mf), mf, t_pn(v_pn), 'linear');
            sm = mean(double(rx_sync > 0) == pn(v_pn));
            if sm < 0.5, sm = 1 - sm; end

            if sm > best_sm
                best_sm   = sm;
                best_info = sprintf('%s  ph=%.1f°  ss=%d', pname, phase_deg, ss);
                best_ss   = ss;
                best_mf   = mf;

                % Extract full packet
                N_total  = PN_LEN + N_enc;
                t_all    = (ss + floor(sps/2)) + (0:N_total-1)' * sps;
                v_all    = t_all >= 1 & t_all <= length(mf);
                rx_sym_all = zeros(N_total, 1);
                rx_sym_all(v_all) = interp1(1:length(mf), mf, t_all(v_all), 'linear');

                % Fix polarity
                if mean(double(rx_sym_all(1:PN_LEN) > 0) == pn) < 0.5
                    rx_sym_all = -rx_sym_all;
                end
                best_bits = rx_sym_all;
                fprintf('  >> Best: %s | sync=%.1f%%\n', best_info, sm*100);
            end
        end
    end
end

fprintf('\n=== PHASE SWEEP RESULT ===\n');
fprintf('  Best: %s  |  Sync: %.1f%%\n', best_info, best_sm*100);

if best_sm < 0.70
    fprintf('  WARNING: sync < 70%%. Check TX amplitude (>0.5 Vpp).\n');
elseif best_sm > 0.95
    fprintf('  Excellent sync.\n');
end

if isempty(best_bits)
    error('No valid packet found. Check hardware settings.');
end

%% STEP 6: Hard decisions on payload
hard_bits = double(best_bits(PN_LEN+1 : PN_LEN+N_enc) > 0);

%% STEP 7: SNR estimate
rx_pay = best_bits(PN_LEN+1 : end);
pos = rx_pay(rx_pay > 0);
neg = rx_pay(rx_pay < 0);
if ~isempty(pos) && ~isempty(neg)
    sep        = mean(pos) - mean(neg);
    sig_avg    = (std(pos) + std(neg)) / 2;
    SNR_est_dB = 20 * log10(sep / (2*sig_avg + eps));
    fprintf('\n[SNR ESTIMATE]: %.1f dB\n', SNR_est_dB);
else
    SNR_est_dB = NaN;
end

%% STEP 8: Decode
switch MODE
    case 'bpsk_unc'
        rx_src = hard_bits;
        ref    = src_bits;
    case 'bpsk_cod'
        dec    = double(decode(hard_bits, 7, 4, 'hamming/binary'));
        rx_src = dec(:);
        ref    = src_bits;
    case 'dbpsk_unc'
        rx_src = diff_decode(hard_bits);
        ref    = src_bits;
    case 'dbpsk_cod'
        ham    = double(decode(hard_bits, 7, 4, 'hamming/binary'));
        rx_src = diff_decode(ham(:));
        ref    = src_bits;
    otherwise
        error('Unknown MODE: %s', MODE);
end

L      = min(length(rx_src), length(ref));
rx_src = rx_src(1:L);
ref    = ref(1:L);

%% STEP 9: BER
n_errors = sum(rx_src ~= ref);
BER      = n_errors / L;

fprintf('\n==============================\n');
fprintf('BER        : %.5f  (%d / %d bits)\n', BER, n_errors, L);
fprintf('SNR (est)  : %.2f dB\n', SNR_est_dB);
if     BER > 0.45, fprintf('NOTE: BER~50%% — pure noise. Check hardware.\n');
elseif BER > 0.10, fprintf('NOTE: Poor link. Increase TX amplitude.\n');
elseif BER > 0.01, fprintf('NOTE: Marginal. Hamming coding helps here.\n');
else,              fprintf('NOTE: Good link quality.\n');
end
fprintf('==============================\n');

%% STEP 10: Audio reconstruction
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
    fprintf('(No audio hardware — skipped)\n');
end

%% STEP 11: Save result
result.MODE=MODE; result.BER=BER; result.pSNR=pSNR;
result.SNR_est=SNR_est_dB; result.n_errors=n_errors; result.n_bits=L;
result.rx_audio=rx_audio; result.best_info=best_info;
result.sync_match=best_sm; result.fc_hz=fc_hz;
result.Fs_cap=Fs_cap; result.sps=sps;
save_name = sprintf('result_%s_snr%.0f.mat', MODE, round(SNR_est_dB));
save(save_name, 'result');
fprintf('Result saved: %s\n', save_name);

%% STEP 12: Plots
rx_sym_payload = best_mf((best_ss + floor(sps/2) + PN_LEN*sps) : sps : end);
rx_sym_payload = rx_sym_payload(1 : min(N_enc, length(rx_sym_payload)));

figure('Name','Waveform','Position',[50 50 900 420]);
subplot(2,1,1);
plot((0:length(audio_clip)-1)/Fs_hw, audio_clip,'b','LineWidth',0.8);
title('Original (TX)'); xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;
subplot(2,1,2);
plot((0:length(rx_audio)-1)/Fs_hw, rx_audio,'r','LineWidth',0.8);
title(sprintf('%s | BER=%.5f | pSNR=%.1fdB | ChSNR~%.1fdB', upper(MODE),BER,pSNR,SNR_est_dB));
xlabel('Time (s)'); ylabel('Amplitude'); ylim([-1.2 1.2]); grid on;
saveas(gcf, sprintf('waveform_%s.png', MODE));

figure('Name','Constellation','Position',[50 50 500 400]);
N_plot = min(2000, length(rx_sym_payload));
scatter(rx_sym_payload(1:N_plot), zeros(N_plot,1), 10, 'r', 'filled', 'MarkerFaceAlpha', 0.4);
hold on; xline(0,'k--','LineWidth',1.5);
title(sprintf('Constellation — %s  (SNR~%.1fdB)', upper(MODE), SNR_est_dB));
xlabel('I'); ylabel('Q'); xlim([-2 2]); ylim([-1 1]); grid on;
saveas(gcf, sprintf('constellation_%s.png', MODE));

figure('Name','Sync Correlation','Position',[50 50 700 300]);
xc_plot = abs(conv(best_mf, flipud(pn_up)));
plot(xc_plot/max(xc_plot+eps),'k','LineWidth',0.5); hold on;
[~,pk] = max(xc_plot);
stem(pk, 1,'r','LineWidth',2,'MarkerSize',8);
title(sprintf('PN Sync Correlation (sync=%.1f%%)', best_sm*100));
xlabel('Sample'); ylabel('Normalised |conv|'); grid on;
saveas(gcf, sprintf('sync_corr_%s.png', MODE));

figure('Name','Eye Diagram','Position',[50 50 600 350]);
n_eyes = min(200, floor(length(best_mf(best_ss:end))/sps));
hold on;
for k = 1:n_eyes
    i0 = best_ss + (k-1)*sps;
    i1 = min(i0+sps-1, length(best_mf));
    seg = best_mf(i0:i1);
    plot(0:length(seg)-1, seg,'Color',[0.2 0.4 0.8 0.15],'LineWidth',0.5);
end
xline(sps/2,'r--','LineWidth',1.5); yline(0,'k','LineWidth',0.5);
title(sprintf('Eye Diagram — %s  (sps=%d)', upper(MODE), sps));
xlabel('Sample within symbol'); ylabel('MF output'); ylim([-2 2]); grid on;
saveas(gcf, sprintf('eye_%s.png', MODE));

fprintf('\nDone.\n');

%% LOCAL FUNCTIONS
function dec = diff_decode(d)
    d = double(d(:));
    dec = [d(1); xor(d(2:end), d(1:end-1))];
end

function aud = bits_to_audio(bits_in)
    bits_in = bits_in(:);
    r = mod(length(bits_in),8);
    if r~=0, bits_in=[bits_in; zeros(8-r,1)]; end
    pcm = bi2de(reshape(bits_in,[],8),'left-msb');
    aud = max(-1, min(1, double(pcm)/255*2-1));
end

function snr_db = perceptual_snr(orig, recon)
    orig=orig(:); recon=recon(:);
    sp=var(orig); ep=var(orig-recon);
    if ep<1e-12, snr_db=100; return; end
    snr_db=10*log10(sp/ep);
end

% ===== STORE SNR & BER =====
if exist('snr_log.mat','file')
    load('snr_log.mat');
else
    snr_vals = [];
    ber_vals = [];
end

snr_vals = [snr_vals SNR_est_dB];
ber_vals = [ber_vals BER];

save('snr_log.mat','snr_vals','ber_vals');

fprintf('\n[LOGGED] SNR = %.2f dB | BER = %.5f\n', SNR_est_dB, BER);