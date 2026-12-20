function [rx, h] = rayleigh_channel(tx, No)
% Rayleigh flat fading + AWGN:  y = h.*x + n
% h = hr + j*hi, hr and hi ~ N(0, 1/2)  ->  E|h|^2 = 1, |h| is Rayleigh
% One independent h per symbol (fast flat fading).
    h  = (randn(size(tx)) + 1j*randn(size(tx))) / sqrt(2);
    rx = awgn_channel(h .* tx, No);   % h.*tx is complex, so complex noise (No/2 per axis)
end
