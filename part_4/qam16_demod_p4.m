function bits = qam16_demod_p4(rx, scale)
    r = rx / scale;
    lut = [0 1 3 2];
    dI = lut((real(r) > -2) + (real(r) > 0) + (real(r) > 2) + 1);
    dQ = lut((imag(r) > -2) + (imag(r) > 0) + (imag(r) > 2) + 1);
    bits = [bitget(dI, 2); bitget(dI, 1); bitget(dQ, 2); bitget(dQ, 1)];
    bits = bits(:).';
end