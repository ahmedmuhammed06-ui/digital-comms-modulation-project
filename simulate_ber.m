function ber = simulate_ber(mapper, demapper, EbNo_dB)
% Monte Carlo BER. Valid for mappers with Eb = 1.
    Eb        = 1;
    minErrors = 200;     % stop a point after this many errors ...
    maxBits   = 1e7;     % ... or after this many bits
    ber = zeros(size(EbNo_dB));

    for i = 1:numel(EbNo_dB)
        No = Eb / 10^(EbNo_dB(i)/10);
        nErr = 0;
        nBits = 0;
        while nErr < minErrors && nBits < maxBits
            bits     = bit_generator();
            tx       = mapper(bits);
            rx       = awgn_channel(tx, No);
            bits_hat = demapper(rx);
            nErr  = nErr + sum(bits ~= bits_hat);
            nBits = nBits + numel(bits);
        end
        ber(i) = nErr / nBits;
        fprintf('Eb/No = %4.1f dB   errors = %5d   bits = %8d   BER = %.3e\n', ...
                EbNo_dB(i), nErr, nBits, ber(i));
    end
    ber(ber == 0) = NaN;   % zero cannot be drawn on a log axis
end
