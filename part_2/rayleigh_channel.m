function [rx, h] = rayleigh_channel(tx, No)
    % Rayleigh flat fading: h = hr + j*hi, each with zero mean and variance 1/2
    h = sqrt(1/2) * (randn(size(tx)) + 1j*randn(size(tx)));
    % Apply the fading, then add the complex AWGN from the shared function
    rx = awgn_channel(h .* tx, No);
end