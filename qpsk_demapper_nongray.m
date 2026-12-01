function bits_hat = qpsk_demapper_nongray(rx)
    b0 = real(rx) > 0;
    q  = imag(rx) > 0;                  % q = b0 XOR b1
    bits_hat = zeros(1, 2*numel(rx));
    bits_hat(1:2:end) = b0;
    bits_hat(2:2:end) = xor(b0, q);     % undo the XOR
end
