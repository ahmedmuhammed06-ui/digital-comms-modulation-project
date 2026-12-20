function [bits_hat, tx] = ofdm_bpsk(bits, EbNo_dB, channel, coded)
% OFDM BPSK transmitter -> channel -> receiver, all blocks in this one file.
%
%   bits     : row vector of information bits. Its length must be a multiple of
%              256 (no coding) or 51 (rate 1/5 repetition coding).
%   EbNo_dB  : Eb/No in dB, Eb = energy per INFORMATION bit. Use Inf for no noise.
%   channel  : 'flat'      one Rayleigh h per OFDM symbol (same for all subcarriers)
%              'selective' independent Rayleigh h[k] on every subcarrier
%              'awgn'      no fading (only used to validate the code)
%   coded    : true  -> rate 1/5 repetition code
%              false -> no coding
%
%   bits_hat : decided information bits, same size as bits
%   tx       : transmitted time signal (with cyclic prefix), one column per OFDM symbol
%
% Chain:  bits -> repetition code -> interleaver -> BPSK mapper -> 256-point IFFT
%         -> cyclic prefix -> channel -> remove prefix -> FFT -> divide by H
%         -> BPSK demapper -> deinterleaver -> repetition decoder -> bits_hat

    N   = 256;     % IFFT size = number of subcarriers (1 BPSK symbol each)
    Ncp = 16;      % cyclic prefix length (samples)
    R   = 5;       % repetition factor

    if coded
        K = floor(N / R);          % 51 information bits per OFDM symbol
    else
        K = N;                     % 256 information bits per OFDM symbol
    end
    assert(mod(numel(bits), K) == 0, 'Number of bits must be a multiple of %d', K);
    nSym = numel(bits) / K;

    % ---- Eb and No --------------------------------------------------------
    % Every subcarrier symbol is +-1 (energy 1), so one OFDM symbol carries
    % N units of energy for K information bits.  The cyclic prefix is treated
    % as overhead and its energy is not counted.
    Eb = N / K;                    % 1 (uncoded) or 256/51 (coded)
    No = Eb / 10^(EbNo_dB/10);

    % ---- Transmitter ------------------------------------------------------
    B = reshape(bits, K, nSym);                         % one column per OFDM symbol

    if coded
        % repeat every bit R times in a row, then add 1 zero: 51*5 + 1 = 256
        rep = reshape(repmat(reshape(B, 1, []), R, 1), K * R, nSym);
        C   = [rep; zeros(N - K * R, nSym)];
    else
        C = B;
    end

    % block interleaver 16 x 16: write row by row, read column by column
    idx = reshape(reshape(1:N, 16, 16).', N, 1);
    Ci  = C(idx, :);

    X = bpsk_mapper(Ci);                                % N x nSym, values +-1

    % unitary IFFT: average power per time sample = 1
    x  = sqrt(N) * ifft(X, N, 1);
    tx = [x(N - Ncp + 1:N, :); x];                      % add cyclic prefix

    % ---- Channel ----------------------------------------------------------
    % Fading is applied in the frequency domain (as the sheet says), AWGN in time.
    switch channel
        case 'flat'
            H = repmat((randn(1, nSym) + 1j * randn(1, nSym)) / sqrt(2), N, 1);
        case 'selective'
            H = (randn(N, nSym) + 1j * randn(N, nSym)) / sqrt(2);
        case 'awgn'
            H = ones(N, nSym);
        otherwise
            error('channel must be ''flat'', ''selective'' or ''awgn''');
    end

    y  = tx(Ncp + 1:end, :);                            % channel input: prefix removed
    Yf = fft(y, N, 1) / sqrt(N);                        % to frequency domain
    y  = sqrt(N) * ifft(H .* Yf, N, 1);                 % apply H[k]
    rx = awgn_channel([y(N - Ncp + 1:N, :); y], No);    % prefix again, then noise

    % ---- Receiver ---------------------------------------------------------
    r  = rx(Ncp + 1:end, :);                            % remove cyclic prefix
    Y  = fft(r, N, 1) / sqrt(N);                        % FFT (unitary)
    Ye = channel_inversion(Y, H);                       % H known at the receiver
    Cd = bpsk_demapper(Ye);                             % hard decisions

    Ch = zeros(N, nSym);
    Ch(idx, :) = Cd;                                    % deinterleave

    if coded
        votes = sum(reshape(Ch(1:K * R, :), R, []), 1); % drop the zero, group the 5 copies
        bits_hat = double(votes > R / 2);               % majority vote
    else
        bits_hat = Ch(:).';
    end
    bits_hat = reshape(bits_hat, size(bits));
end
