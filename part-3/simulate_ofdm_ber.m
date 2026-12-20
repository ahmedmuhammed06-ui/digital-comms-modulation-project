function ber = simulate_ofdm_ber(EbNo_dB, channel, coded)
% Monte Carlo BER of the BPSK OFDM system for one channel / coding case.
% Uses the shared bit_generator, and repeats it until there are enough bits.
    if coded, K = 51; else, K = 256; end    % information bits per OFDM symbol
    nSymBatch = 200;                        % OFDM symbols per batch
    nPerBatch = K * nSymBatch;

    % In flat fading all bits of an OFDM symbol share one fade, so errors come in
    % bursts. Besides counting errors we also require many independent fades.
    minErrors  = 1000;                      % stop a point after this many errors ...
    minSymbols = 30000;                     % ... and at least this many OFDM symbols,
    maxBits    = 2e7;                       % or after this many bits at most
    ber = zeros(size(EbNo_dB));

    for i = 1:numel(EbNo_dB)
        nErr = 0;  nBits = 0;
        while (nErr < minErrors || nBits < K * minSymbols) && nBits < maxBits
            bits = [];
            while numel(bits) < nPerBatch
                bits = [bits, bit_generator()];
            end
            bits = bits(1:nPerBatch);

            bits_hat = ofdm_bpsk(bits, EbNo_dB(i), channel, coded);

            nErr  = nErr + sum(bits ~= bits_hat);
            nBits = nBits + nPerBatch;
        end
        ber(i) = nErr / nBits;
        fprintf('%-9s coded=%d  Eb/No = %4.1f dB   errors = %5d   bits = %9d   BER = %.3e\n', ...
                channel, coded, EbNo_dB(i), nErr, nBits, ber(i));
    end
    ber(ber == 0) = NaN;                    % zero cannot be drawn on a log axis
end
