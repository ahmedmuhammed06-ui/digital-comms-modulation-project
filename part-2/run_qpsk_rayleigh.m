clear; clc; close all;
rng(1);

EbNo_dB = 0:2:30;
EbNo    = 10.^(EbNo_dB/10);

%% Simulation
ber_qpsk_ray  = simulate_ber_rayleigh(@qpsk_mapper, @qpsk_demapper, EbNo_dB);
ber_bpsk_ray  = simulate_ber_rayleigh(@bpsk_mapper, @bpsk_demapper, EbNo_dB);  % cross-check

%% Theory
th_ray  = theory_rayleigh_psk(EbNo_dB);
th_awgn = 0.5*erfc(sqrt(EbNo));
th_asym = 1 ./ (4*EbNo);                    % high-SNR approximation
th_awgn(th_awgn == 0) = NaN;               % underflow: cannot be drawn on a log axis

%% Figure 1: BER vs Eb/No
figure;
semilogy(EbNo_dB, th_ray, 'k-', 'LineWidth', 1.5); hold on;
semilogy(EbNo_dB, ber_qpsk_ray, 'rs', 'MarkerSize', 9, 'LineWidth', 1.5);
semilogy(EbNo_dB, ber_bpsk_ray, 'bx', 'MarkerSize', 8, 'LineWidth', 1.5);
semilogy(EbNo_dB, th_awgn, 'g--', 'LineWidth', 1.2);
semilogy(EbNo_dB, th_asym, 'm:', 'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER'); ylim([1e-5 1]);
title('QPSK over Rayleigh flat fading (channel known at the receiver)');
legend('Theory, Rayleigh', 'QPSK simulated', 'BPSK simulated', ...
       'Theory, AWGN only', '1/(4 E_b/N_0)', 'Location', 'southwest');

%% Figure 2: constellation before and after channel inversion (15 dB)
No = 1 / 10^(15/10);
tx = qpsk_mapper(randi([0 1], 1, 4000));
[rx, h] = rayleigh_channel(tx, No);
figure;
subplot(1,2,1); plot(real(rx), imag(rx), '.'); grid on; axis equal;
title('Received y = h x + n'); xlabel('I'); ylabel('Q');
subplot(1,2,2); plot(real(channel_inversion(rx,h)), imag(channel_inversion(rx,h)), '.'); grid on; axis equal;
title('After channel inversion y/h'); xlabel('I'); ylabel('Q');

save('ber_qpsk_rayleigh.mat', 'EbNo_dB', 'ber_qpsk_ray', 'ber_bpsk_ray', 'th_ray', 'th_awgn');
