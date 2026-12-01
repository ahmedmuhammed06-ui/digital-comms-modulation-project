function bits_hat = qpsk_demapper(rx)
    bits_hat = zeros(1, 2*numel(rx));
    bits_hat(1:2:end) = real(rx) > 0;   % b0 from I
    bits_hat(2:2:end) = imag(rx) > 0;   % b1 from Q
end
