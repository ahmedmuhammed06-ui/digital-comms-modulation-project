function symbols = qpsk_mapper_nongray(bits)
% Figure 3: 00 -> (-1,-1), 01 -> (-1,+1), 10 -> (+1,+1), 11 -> (+1,-1)
% b0 sets I; Q is +1 when the two bits differ
    assert(mod(numel(bits), 2) == 0, 'QPSK needs an even number of bits');
    b0 = bits(1:2:end);
    b1 = bits(2:2:end);
    symbols = (2*b0 - 1) + 1j*(2*xor(b0, b1) - 1);
end
