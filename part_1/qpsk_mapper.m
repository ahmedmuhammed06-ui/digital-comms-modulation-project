function symbols = qpsk_mapper(bits)
% Figure 2 (Gray): b0 sets I, b1 sets Q, 0 -> -1, 1 -> +1   (Es = 2, Eb = 1)
    assert(mod(numel(bits), 2) == 0, 'QPSK needs an even number of bits');
    b0 = bits(1:2:end);
    b1 = bits(2:2:end);
    symbols = (2*b0 - 1) + 1j*(2*b1 - 1);
end
