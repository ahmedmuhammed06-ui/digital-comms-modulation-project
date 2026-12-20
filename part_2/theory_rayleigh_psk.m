function ber = theory_rayleigh_psk(EbNo_dB)
% Exact BER of BPSK and Gray QPSK over Rayleigh flat fading, E|h|^2 = 1
    g   = 10.^(EbNo_dB/10);
    ber = 0.5 * (1 - sqrt(g ./ (1 + g)));
end
