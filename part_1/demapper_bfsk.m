function bits = demapper_bfsk(rx)
    bits = double(real(rx) < imag(rx));
end