function symbols = bpsk_mapper(bits)
% bit 0 -> -1 , bit 1 -> +1   (Es = Eb = 1)
    symbols = 2*bits - 1;
end
