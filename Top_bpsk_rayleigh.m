clear; clc; close all;

Eb = 1;
SNR_dB = 0:1:30;
SNR = 10.^(SNR_dB/10);
numTrials = 1000;

ber = zeros(size(SNR));

for n = 1:numel(SNR)
    No = Eb / SNR(n);
    errors = 0;
    total = 0;
    for t = 1:numTrials
        bits = bit_generator();
        % Binary Phase Shift Keying mapper: 0 -> -sqrt(Eb), 1 -> +sqrt(Eb)
        tx = sqrt(Eb) * (2*bits - 1);
        [rx, h] = rayleigh_channel(tx, No);
        rxBits = demapper_bpsk_rayleigh(rx, h);
        errors = errors + sum(bits ~= rxBits);
        total = total + numel(bits);
    end
    ber(n) = errors / total;
end

SNR_th_dB = 0:0.1:30;
SNR_th = 10.^(SNR_th_dB/10);
ber_th = 0.5 * (1 - sqrt(SNR_th ./ (1 + SNR_th)));

figure;
semilogy(SNR_dB, ber, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(SNR_th_dB, ber_th, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('SNR = Eb/N0 (dB)');
ylabel('Bit Error Rate (BER)');
title('Binary Phase Shift Keying over Rayleigh Flat Fading: BER versus SNR');
legend('Simulated', 'Theoretical', 'Location', 'southwest');
ylim([1e-5 1]);