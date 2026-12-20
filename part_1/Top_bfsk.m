clear; clc; close all;

Eb = 1;
EbN0_dB = 0:1:12;
EbN0 = 10.^(EbN0_dB/10);
numTrials = 1000;

ber = zeros(size(EbN0));

for n = 1:numel(EbN0)
    No = Eb / EbN0(n);
    errors = 0;
    total = 0;
    for t = 1:numTrials
        bits = bit_generator();
        tx = mapper_bfsk(bits, Eb);
        rx = awgn_channel(tx, No);
        rxBits = demapper_bfsk(rx);
        errors = errors + sum(bits ~= rxBits);
        total = total + numel(bits);
    end
    ber(n) = errors / total;
end

EbN0_th_dB = 0:0.1:12;
EbN0_th = 10.^(EbN0_th_dB/10);
ber_th = 0.5 * erfc(sqrt(EbN0_th / 2));

figure;
semilogy(EbN0_dB, ber, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_th_dB, ber_th, 'r--', 'LineWidth', 1.5);
grid on;
xlabel('Eb/N0 (dB)');
ylabel('Bit Error Rate');
title('Binary Frequency Shift Keying: Bit Error Rate versus Eb/N0');
legend('Simulated', 'Theoretical', 'Location', 'southwest');
ylim([1e-6 1]);

Ns = 16;
numBlocks = 20;
allBits = [];
for k = 1:numBlocks
    allBits = [allBits bit_generator()];
end

t = (0:Ns-1)' / Ns;
s1 = sqrt(2 * Eb) * exp(-1j * pi * t);
s2 = sqrt(2 * Eb) * exp(1j * pi * t);
wave = s1 * double(allBits == 0) + s2 * double(allBits == 1);
x = wave(:).';

segLen = 128 * Ns;
numSeg = floor(numel(x) / segLen);
w = 0.5 - 0.5 * cos(2*pi*(0:segLen-1) / segLen);
Fs = Ns;

Pxx = zeros(1, segLen);
for k = 1:numSeg
    seg = x((k-1)*segLen+1 : k*segLen) .* w;
    Pxx = Pxx + abs(fft(seg)).^2;
end
Pxx = fftshift(Pxx / (numSeg * Fs * sum(w.^2)));
f = (-segLen/2 : segLen/2-1) * Fs / segLen;

figure;
plot(f, Pxx, 'LineWidth', 1.2);
grid on;
xlim([-4 4]);
xlabel('Frequency x Bit Duration (f Tb)');
ylabel('Power Spectral Density');
title('Binary Frequency Shift Keying: Baseband Equivalent Power Spectral Density (Linear Scale)');

figure;
plot(f, 10*log10(Pxx), 'LineWidth', 1.2);
grid on;
xlim([-4 4]);
xlabel('Frequency x Bit Duration (f Tb)');
ylabel('Power Spectral Density (dB)');
title('Binary Frequency Shift Keying: Baseband Equivalent Power Spectral Density (dB Scale)');