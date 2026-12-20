clear; clc; close all;

n = 255;
k = 131;
R = k / n;
blocks = 24;
numInfo = k * blocks;

Eb = 1;
Ec = R * Eb;
EbN0_dB = 0:1:12;
EbN0 = 10.^(EbN0_dB/10);
numTrials = 100;

berQam = zeros(size(EbN0));
berQpsk = zeros(size(EbN0));

for i = 1:numel(EbN0)
    No = Eb / EbN0(i);
    errQam = 0;
    errQpsk = 0;
    total = 0;
    for t = 1:numTrials
        bits = [bit_generator() bit_generator()];
        bits = bits(1:numInfo);

        msg = gf(reshape(bits, k, []).');
        code = bchenc(msg, n, k);
        coded = reshape(double(code.x).', 1, []);

        scaleQam = sqrt(4 * Ec / 10);
        tx = qam16_mod_p4(coded, scaleQam);
        rx = awgn_channel(tx, No);
        rxCoded = qam16_demod_p4(rx, scaleQam);
        dec = bchdec(gf(reshape(rxCoded, n, []).'), n, k);
        decBits = reshape(double(dec.x).', 1, []);
        errQam = errQam + sum(bits ~= decBits);

        tx = qpsk_mod_p4(coded, sqrt(Ec));
        rx = awgn_channel(tx, No);
        rxCoded = qpsk_demod_p4(rx);
        dec = bchdec(gf(reshape(rxCoded, n, []).'), n, k);
        decBits = reshape(double(dec.x).', 1, []);
        errQpsk = errQpsk + sum(bits ~= decBits);

        total = total + numInfo;
    end
    berQam(i) = errQam / total;
    berQpsk(i) = errQpsk / total;
end

EbN0_th_dB = 0:0.1:12;
EbN0_th = 10.^(EbN0_th_dB/10);
berQpskUncoded = 0.5 * erfc(sqrt(EbN0_th));
berQamUncoded = 0.375 * erfc(sqrt(EbN0_th / 2.5));

figure;
semilogy(EbN0_dB, berQam, 'bo-', 'LineWidth', 1.5); hold on;
semilogy(EbN0_dB, berQpsk, 'rs-', 'LineWidth', 1.5);
semilogy(EbN0_th_dB, berQamUncoded, 'b--', 'LineWidth', 1);
semilogy(EbN0_th_dB, berQpskUncoded, 'r--', 'LineWidth', 1);
grid on;
xlabel('Eb/N0 per information bit (dB)');
ylabel('Bit Error Rate (BER)');
title('(255,131) Bose-Chaudhuri-Hocquenghem Code: 16-QAM versus QPSK');
legend('16-QAM coded', 'QPSK coded', '16-QAM uncoded (theory)', 'QPSK uncoded (theory)', 'Location', 'southwest');
ylim([1e-5 1]);