clc; clear; close all;

% ===== LOAD LOG =====
load('snr_log.mat');

% ===== SORT DATA =====
[snr_vals, idx] = sort(snr_vals);
ber_vals = ber_vals(idx);

% ===== REMOVE ZERO BER (log plot issue) =====
ber_vals(ber_vals == 0) = 1e-5;

% ===== THEORETICAL =====
snr_th = 0:20;
EbN0 = 10.^(snr_th/10);
ber_th = 0.5 * erfc(sqrt(EbN0));

% ===== PLOT =====
figure;

semilogy(snr_vals, ber_vals, 'ro-', 'LineWidth', 2, 'MarkerSize', 8);
hold on;
semilogy(snr_th, ber_th, 'b--', 'LineWidth', 2);

grid on;

xlabel('SNR (dB)');
ylabel('BER');
title('BER vs SNR (Experimental vs Theoretical)');

legend('Experimental','Theoretical');

xlim([0 20]);
ylim([1e-5 1]);

% ===== SAVE =====
saveas(gcf,'snr_vs_ber.png');

disp('Plot saved as snr_vs_ber.png');