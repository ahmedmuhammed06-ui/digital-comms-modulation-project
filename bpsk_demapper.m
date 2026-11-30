function bits_hat = bpsk_demapper(rx)
% Decision boundary is the Q axis (I = 0)
    bits_hat = double(real(rx) > 0);
end
