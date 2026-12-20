function bits = demapper_bpsk_rayleigh(rx, h)
    % Channel inversion (channel known at the receiver)
    eq = rx ./ h;
    % Hard decision with threshold 0
    bits = double(real(eq) > 0);
end