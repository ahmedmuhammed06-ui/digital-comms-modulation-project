clear; clc; close all;

Eb = 1;
bitsPerSymbol = 3;
gray = [0 1 3 2 6 7 5 4];
EbN0_dB = 0:1:12;
EbN0 = 10.^(EbN0_dB/10);
numTrials = 1000;

amplitude = sqrt(bitsPerSymbol * Eb);
ber = zeros(size(EbN0));

for n = 1:numel(EbN0)
    No = Eb / EbN0(n);
    errors = 0;
    total = 0;
    for t = 1:numTrials
        bits = bit_generator();
        tx = mapper_8psk(bits, amplitude, gray);
        rx = awgn_channel(tx, No);
        rxBits = demapper_8psk(rx, gray);
        errors = errors + sum(bits ~= rxBits);
        total = total + numel(bits);
    end
    ber(n) = errors / total;
end

EbN0_th_dB = 0:0.1:12;
EbN0_th = 10.^(EbN0_th_dB/10);
Pe_th = erfc(sqrt(bitsPerSymbol * EbN0_th) * sin(pi/8));
ber_th = Pe_th / bitsPerSymbol;

figure;
semilogy(EbN0_dB, ber, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_th_dB, ber_th, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Eb/N0 (dB)');
ylabel('Bit Error Rate (BER)');
title('8PSK: Bit Error Rate versus Eb/N0');
legend('Simulated', 'Theoretical (tight upper bound)', 'Location', 'southwest');
ylim([1e-6 1]);