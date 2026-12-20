% 1) Statistics of the channel
N = 1e6;  tx = ones(1,N);
[~, h] = rayleigh_channel(tx, 1);
fprintf('mean(h) = %.4f%+.4fj (0), E|h|^2 = %.4f (1), var(hr) = %.4f, var(hi) = %.4f (0.5)\n', ...
        real(mean(h)), imag(mean(h)), mean(abs(h).^2), var(real(h)), var(imag(h)));
% 2) Noise-free: inversion must give back the symbols exactly
bits = bit_generator();
tx = qpsk_mapper(bits);
[rx, h] = rayleigh_channel(tx, 1e-12);
assert(isequal(qpsk_demapper(channel_inversion(rx, h)), bits));
disp('Rayleigh tests passed');
