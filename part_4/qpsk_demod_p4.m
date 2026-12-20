function bits = qpsk_demod_p4(rx)
    bits = [real(rx) > 0; imag(rx) > 0];
    bits = double(bits(:).');
end