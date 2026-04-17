%% =========================================================
%  BER CURVE ASSEMBLY — Combine multi-SNR hardware captures
%  EEP3010 Lab — Group 5
%
%  After running RX_process.m at multiple power levels (SNR points),
%  run this script to assemble the BER vs SNR curve and overlay
%  theoretical predictions.
%
%  WORKFLOW:
%    At each transmit power level in the lab:
%      1. Capture all 4 scenarios -> save as rx_*_snrN.csv
%      2. Set RX_FILE_SUFFIX = '_snrN' in RX_process.m and run it
%      3. This saves hw_results_snrN.mat
%    Then run THIS script to combine all .mat files into final curves.
%
%  Recommended SNR points: 5 to 7 levels covering roughly 2–14 dB
%  Adjust transmit amplitude on the function generator between runs.
%% =========================================================

clc; clear; close all;

%% --- Find all hw_results_*.mat files ---
mat_files = dir('hw_results*.mat');

if isempty(mat_files)
    error('No hw_results*.mat files found. Run RX_process.m first for each SNR level.');
end

fprintf('Found %d result file(s):\n', length(mat_files));
for i = 1:length(mat_files)
    fprintf('  %s\n', mat_files(i).name);
end

%% --- Preallocate ---
n_points = length(mat_files);
SNR_hw   = zeros(1, n_points);      % estimated channel SNR per capture

BER_bpsk_uc  = zeros(1, n_points);
BER_bpsk_cod = zeros(1, n_points);
BER_dbpsk_uc = zeros(1, n_points);
BER_dbpsk_cod= zeros(1, n_points);

pSNR_bpsk_cod  = zeros(1, n_points);
pSNR_dbpsk_cod = zeros(1, n_points);

%% --- Extract data from each file ---
for i = 1:n_points
    d = load(mat_files(i).name);
    r = d.results;

    % Average SNR estimate across all scenarios for this capture
    snrs = [r.SNR_est];
    SNR_hw(i) = nanmean(snrs);

    % BER for each scenario
    % results order: 1=BPSK unc, 2=BPSK cod, 3=DBPSK unc, 4=DBPSK cod
    BER_bpsk_uc(i)   = r(1).BER;
    BER_bpsk_cod(i)  = r(2).BER;
    BER_dbpsk_uc(i)  = r(3).BER;
    BER_dbpsk_cod(i) = r(4).BER;

    pSNR_bpsk_cod(i)  = r(2).pSNR;
    pSNR_dbpsk_cod(i) = r(4).pSNR;
end

% Sort by SNR
[SNR_hw, sort_idx] = sort(SNR_hw);
BER_bpsk_uc   = BER_bpsk_uc(sort_idx);
BER_bpsk_cod  = BER_bpsk_cod(sort_idx);
BER_dbpsk_uc  = BER_dbpsk_uc(sort_idx);
BER_dbpsk_cod = BER_dbpsk_cod(sort_idx);
pSNR_bpsk_cod  = pSNR_bpsk_cod(sort_idx);
pSNR_dbpsk_cod = pSNR_dbpsk_cod(sort_idx);

%% --- Theoretical curves ---
EbN0_th  = -2:0.1:16;
EbN0_lin = 10.^(EbN0_th/10);
BER_th_bpsk  = qfunc(sqrt(2 * EbN0_lin));
BER_th_dbpsk = 0.5 * exp(-EbN0_lin);

%% --- SIMULATION curves (for overlay comparison) ---
% Load source info from metadata if available
if isfile('tx_metadata.mat')
    load('tx_metadata.mat', 'tx_bits','enc_bits','N_tx','N_enc','pad_len','x','fs');
    has_meta = true;
    fprintf('\nGenerating simulation overlay curves...\n');

    bpsk_sym   = 2*enc_bits - 1;
    diff_c     = zeros(N_enc,1); diff_c(1)=enc_bits(1);
    for i = 2:N_enc; diff_c(i) = xor(diff_c(i-1), enc_bits(i)); end
    dbpsk_sym  = 2*diff_c - 1;

    SNR_sim    = -2:1:14;
    BER_sim_bpsk_uc  = zeros(1,length(SNR_sim));
    BER_sim_bpsk_cod = zeros(1,length(SNR_sim));
    BER_sim_dbpsk_uc = zeros(1,length(SNR_sim));
    BER_sim_dbpsk_cod= zeros(1,length(SNR_sim));

    for k = 1:length(SNR_sim)
        snr = SNR_sim(k);
        r1 = awgn(bpsk_sym, snr, 'measured');
        BER_sim_bpsk_uc(k) = mean(double(r1>0) ~= enc_bits);
        r2 = awgn(bpsk_sym, snr, 'measured');
        d2 = double(decode(double(r2>0),7,4,'hamming/binary')); d2=d2(:);
        BER_sim_bpsk_cod(k) = mean(d2 ~= tx_bits);
        r3 = awgn(dbpsk_sym, snr, 'measured');
        hd3 = double(r3>0);
        BER_sim_dbpsk_uc(k) = mean(diff_dec(hd3) ~= enc_bits);
        r4 = awgn(dbpsk_sym, snr, 'measured');
        hd4 = double(decode(double(r4>0),7,4,'hamming/binary')); hd4=hd4(:);
        BER_sim_dbpsk_cod(k) = mean(diff_dec(hd4) ~= tx_bits);
    end
else
    has_meta = false;
    fprintf('tx_metadata.mat not found — simulation overlay skipped.\n');
end

%% =========================================================
%  PLOT 1: BER vs SNR — Hardware + Simulation + Theoretical
%% =========================================================

figure('Name','BER vs SNR — Hardware Results','Position',[50 50 900 560]);

% Theoretical lines
semilogy(EbN0_th, BER_th_bpsk,  'k-',  'LineWidth',2.0, 'DisplayName','Theoretical BPSK');  hold on;
semilogy(EbN0_th, BER_th_dbpsk, 'k--', 'LineWidth',2.0, 'DisplayName','Theoretical DBPSK');

% Simulation overlays (dashed, smaller markers)
if has_meta
    semilogy(SNR_sim, BER_sim_bpsk_uc,   'r--', 'LineWidth',1.0, 'DisplayName','Sim: BPSK Uncoded');
    semilogy(SNR_sim, BER_sim_bpsk_cod,  'g--', 'LineWidth',1.0, 'DisplayName','Sim: BPSK+Hamming');
    semilogy(SNR_sim, BER_sim_dbpsk_uc,  'm--', 'LineWidth',1.0, 'DisplayName','Sim: DBPSK Uncoded');
    semilogy(SNR_sim, BER_sim_dbpsk_cod, 'c--', 'LineWidth',1.0, 'DisplayName','Sim: DBPSK+Hamming');
end

% Hardware measurements (solid lines with large markers)
semilogy(SNR_hw, BER_bpsk_uc,   'r-o',  'LineWidth',2.0,'MarkerSize',9,'MarkerFaceColor','r', 'DisplayName','HW: BPSK Uncoded');
semilogy(SNR_hw, BER_bpsk_cod,  'g-s',  'LineWidth',2.0,'MarkerSize',9,'MarkerFaceColor','g', 'DisplayName','HW: BPSK+Hamming');
semilogy(SNR_hw, BER_dbpsk_uc,  'm-^',  'LineWidth',2.0,'MarkerSize',9,'MarkerFaceColor','m', 'DisplayName','HW: DBPSK Uncoded');
semilogy(SNR_hw, BER_dbpsk_cod, 'c-d',  'LineWidth',2.0,'MarkerSize',9,'MarkerFaceColor','c', 'DisplayName','HW: DBPSK+Hamming');

grid on; grid minor;
xlabel('Eb/N0 (dB)'); ylabel('Bit Error Rate (BER)');
title('BER vs SNR — Hardware Measurements vs Simulation');
legend('Location','southwest','FontSize',8,'NumColumns',2);
ylim([1e-5 1]); xlim([-2 16]);
saveas(gcf,'BER_vs_SNR_hardware.png');

%% =========================================================
%  PLOT 2: Perceptual Audio SNR
%% =========================================================

figure('Name','Perceptual SNR — Hardware','Position',[50 50 700 420]);
plot(SNR_hw, pSNR_bpsk_cod,  'g-s','LineWidth',2,'MarkerSize',8,'MarkerFaceColor','g', 'DisplayName','BPSK + Hamming');  hold on;
plot(SNR_hw, pSNR_dbpsk_cod, 'c-d','LineWidth',2,'MarkerSize',8,'MarkerFaceColor','c', 'DisplayName','DBPSK + Hamming');
grid on; grid minor;
xlabel('Channel SNR (dB)'); ylabel('Perceptual Output SNR (dB)');
title('Perceptual Audio Quality vs Channel SNR (Hardware)');
legend('Location','northwest');
saveas(gcf,'Perceptual_SNR_hardware.png');

%% =========================================================
%  PRINT SUMMARY TABLE
%% =========================================================

fprintf('\n=================== HARDWARE BER RESULTS ===================\n');
fprintf('%-6s  %-12s  %-12s  %-14s  %-14s\n', ...
    'SNR', 'BPSK Unc', 'BPSK+H', 'DBPSK Unc', 'DBPSK+H');
fprintf('%-6s  %-12s  %-12s  %-14s  %-14s\n', ...
    '(dB)', '(BER)', '(BER)', '(BER)', '(BER)');
fprintf('%s\n', repmat('-',1,65));
for i = 1:n_points
    fprintf('%-6.1f  %-12.5f  %-12.5f  %-14.5f  %-14.5f\n', ...
        SNR_hw(i), BER_bpsk_uc(i), BER_bpsk_cod(i), BER_dbpsk_uc(i), BER_dbpsk_cod(i));
end
fprintf('=============================================================\n');

%% =========================================================
%  LOCAL FUNCTIONS
%% =========================================================

function dec = diff_dec(d)
    d   = double(d(:));
    dec = [d(1); xor(d(2:end), d(1:end-1))];
end
