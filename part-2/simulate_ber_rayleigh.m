function ber = simulate_ber_rayleigh(mapper, demapper, EbNo_dB)
% Monte Carlo BER over Rayleigh flat fading with perfect channel knowledge.
% Valid for mappers with Eb = 1.
    Eb        = 1;
    minErrors = 1000;
    maxBits   = 2e7;
    ber = zeros(size(EbNo_dB));

    for i = 1:numel(EbNo_dB)
        No = Eb / 10^(EbNo_dB(i)/10);
        nErr = 0;  nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits     = bit_generator();
            tx       = mapper(bits);
            [rx, h]  = rayleigh_channel(tx, No);
            y_eq     = channel_inversion(rx, h);
            bits_hat = demapper(y_eq);
            nErr  = nErr + sum(bits ~= bits_hat);
            nBits = nBits + numel(bits);
        end
        ber(i) = nErr / nBits;
        fprintf('Eb/No = %4.1f dB   errors = %5d   bits = %9d   BER = %.3e\n', ...
                EbNo_dB(i), nErr, nBits, ber(i));
    end
    ber(ber == 0) = NaN;
end
