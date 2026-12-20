clear; clc; close all;
rng(1);                                  % repeatable results

EbNo_dB = 0:1:10;
EbNo    = 10.^(EbNo_dB/10);

%% Simulation
ber_bpsk    = simulate_ber(@bpsk_mapper, @bpsk_demapper, EbNo_dB);
ber_qpsk    = simulate_ber(@qpsk_mapper, @qpsk_demapper, EbNo_dB);
ber_qpsk_ng = simulate_ber(@qpsk_mapper_nongray, @qpsk_demapper_nongray, EbNo_dB);

%% Theory
p         = 0.5*erfc(sqrt(EbNo));        % BPSK and Gray QPSK
th_gray   = p;
th_nongray = 1.5*p - p.^2;

%% Figure 1: BPSK and Gray QPSK
figure;
semilogy(EbNo_dB, th_gray, 'k-', 'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, ber_bpsk, 'bo', 'MarkerSize', 9, 'LineWidth', 1.5);
semilogy(EbNo_dB, ber_qpsk, 'rx', 'MarkerSize', 9, 'LineWidth', 1.5);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('BER of BPSK and QPSK over AWGN');
legend('Theory (BPSK and QPSK)', 'BPSK simulated', 'QPSK simulated', 'Location', 'southwest');

%% Figure 2: Gray (Fig. 2) vs non-Gray (Fig. 3) QPSK
figure;
semilogy(EbNo_dB, th_gray, 'b-', 'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, ber_qpsk, 'bo', 'MarkerSize', 9, 'LineWidth', 1.5);
semilogy(EbNo_dB, th_nongray, 'r-', 'LineWidth', 1.5);
semilogy(EbNo_dB, ber_qpsk_ng, 'rs', 'MarkerSize', 9, 'LineWidth', 1.5);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER');
title('QPSK: Gray vs non-Gray mapping');
legend('Gray theory', 'Gray simulated', 'Non-Gray theory', 'Non-Gray simulated', 'Location', 'southwest');

save('ber_bpsk_qpsk.mat', 'EbNo_dB', 'ber_bpsk', 'ber_qpsk', 'ber_qpsk_ng', 'th_gray', 'th_nongray');
