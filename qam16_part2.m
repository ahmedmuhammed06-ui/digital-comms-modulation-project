%% Digital Communications - Project Part 2
%  16-QAM BER Performance over Rayleigh Flat Fading Channel
%  Compatible with MATLAB R2015a (No Toolboxes Required)

clear; clc; close all;

%% 1. Simulation Parameters
k           = 4;                % Bits per 16-QAM symbol: log2(16) = 4
num_symbols = 5e5;              % Number of 16-QAM symbols per SNR point
num_bits    = num_symbols * k;  % Total bits per SNR point (2,000,000 bits)
EbN0_dB     = 0:2:30;           % SNR = Eb/N0 range in dB

% Average Symbol Energy (Es) and Bit Energy (Eb) for levels {-3, -1, +1, +3}:
% E[I^2] = E[Q^2] = ((-3)^2 + (-1)^2 + (+1)^2 + (+3)^2) / 4 = 5
% Es = E[I^2] + E[Q^2] = 10,  Eb = Es / 4 = 2.5
Es = 10;
Eb = Es / k;

%% 2. Monte Carlo Simulation over Rayleigh Flat Fading + AWGN
num_snr       = length(EbN0_dB);
BER_sim       = zeros(1, num_snr);
rx_raw_20dB   = [];
rx_eq_20dB    = [];

for idx = 1:num_snr
    % Step a: Generate random binary data stream
    tx_bits    = randi([0 1], num_bits, 1);
    bit_groups = reshape(tx_bits, k, num_symbols).';

    b0 = bit_groups(:, 1);
    b1 = bit_groups(:, 2);
    b2 = bit_groups(:, 3);
    b3 = bit_groups(:, 4);

    % Step b: Generate 16-QAM symbols (Gray constellation in Page 3)
    %   b0 b1 -> I:  00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
    %   b2 b3 -> Q:  00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
    I_tx = (2 * b0 - 1) .* (3 - 2 * b1);
    Q_tx = (2 * b2 - 1) .* (3 - 2 * b3);
    x    = I_tx + 1i * Q_tx;

    % Step c: Generate Rayleigh flat fading channel h = hr + j*hi
    %   hr ~ N(0, 1/2),  hi ~ N(0, 1/2)  =>  E[|h|^2] = 1
    hr = sqrt(0.5) * randn(num_symbols, 1);
    hi = sqrt(0.5) * randn(num_symbols, 1);
    h  = hr + 1i * hi;

    % Generate complex AWGN n = nc + j*ns
    %   nc ~ N(0, N0/2), ns ~ N(0, N0/2), where SNR = Eb / N0
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    N0       = Eb / EbN0_lin;
    sigma_n  = sqrt(N0 / 2);
    n        = sigma_n * (randn(num_symbols, 1) + 1i * randn(num_symbols, 1));

    % Step d: Received baseband symbol vector y_k = h_k * x_k + n_k
    y = h .* x + n;

    % Step e: Channel compensation (Channel Inversion / Zero-Forcing, perfect CSI)
    y_eq = y ./ h;

    % Save 2000 samples at Eb/N0 = 20 dB for constellation visualization
    if EbN0_dB(idx) == 20
        rx_raw_20dB = y(1:2000);
        rx_eq_20dB  = y_eq(1:2000);
    end

    % Hard-decision 16-QAM Demapper (ML decision boundaries at -2, 0, +2)
    r_I = real(y_eq);
    r_Q = imag(y_eq);

    I_hat = zeros(num_symbols, 1);
    I_hat(r_I < -2)            = -3;
    I_hat(r_I >= -2 & r_I < 0) = -1;
    I_hat(r_I >= 0  & r_I < 2) =  1;
    I_hat(r_I >= 2)            =  3;

    Q_hat = zeros(num_symbols, 1);
    Q_hat(r_Q < -2)            = -3;
    Q_hat(r_Q >= -2 & r_Q < 0) = -1;
    Q_hat(r_Q >= 0  & r_Q < 2) =  1;
    Q_hat(r_Q >= 2)            =  3;

    % Demap decided symbols back to bits [b0_hat, b1_hat, b2_hat, b3_hat]
    b0_hat = double(I_hat > 0);
    b1_hat = double(abs(I_hat) == 1);
    b2_hat = double(Q_hat > 0);
    b3_hat = double(abs(Q_hat) == 1);

    rx_bit_groups = [b0_hat, b1_hat, b2_hat, b3_hat];
    rx_bits       = reshape(rx_bit_groups.', num_bits, 1);

    % Step f: Compute BER for current SNR = Eb/N0
    BER_sim(idx) = sum(rx_bits ~= tx_bits) / num_bits;
end

%% 3. Theoretical BER Curves (Rayleigh Flat Fading vs. AWGN Reference)
EbN0_lin_vec = 10.^(EbN0_dB / 10);

% Exact closed-form Gray-coded 16-QAM BER over Rayleigh Flat Fading:
% Averaging conditional 16-QAM AWGN BER over |h|^2 ~ Exp(1) using
% E[erfc(sqrt(c * alpha))] = 1 - sqrt(c / (1 + c))
c1 = 0.4 * EbN0_lin_vec;
c2 = 3.6 * EbN0_lin_vec;
c3 = 10.0 * EbN0_lin_vec;
BER_theo_rayleigh = 0.5 ...
    - (3/8) * sqrt(c1 ./ (1 + c1)) ...
    - (1/4) * sqrt(c2 ./ (1 + c2)) ...
    + (1/8) * sqrt(c3 ./ (1 + c3));

% Exact Gray-coded 16-QAM BER over pure AWGN (Part 1 reference)
arg_awgn      = sqrt(0.4 * EbN0_lin_vec);
BER_theo_awgn = (3/8) * erfc(arg_awgn) ...
              + (1/4) * erfc(3 * arg_awgn) ...
              - (1/8) * erfc(5 * arg_awgn);

%% 4. Print Numerical Summary in Command Window
fprintf('========================================================================\n');
fprintf(' Eb/N0 (dB) | Simulated Rayleigh BER | Theoretical Rayleigh | AWGN Theo.\n');
fprintf('------------------------------------------------------------------------\n');
for idx = 1:num_snr
    fprintf('    %3d     |      %.5e       |     %.5e      |  %.3e\n', ...
        EbN0_dB(idx), BER_sim(idx), BER_theo_rayleigh(idx), BER_theo_awgn(idx));
end
fprintf('========================================================================\n');

%% 5. Plot 1: Step h - 16-QAM BER vs. SNR (Rayleigh Flat Fading)
figure('Name', 'Part 2: 16-QAM BER over Rayleigh Flat Fading', 'Color', 'w');
semilogy(EbN0_dB, BER_theo_rayleigh, 'b-', 'LineWidth', 2);
hold on;
semilogy(EbN0_dB, BER_sim, 'ro', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
semilogy(EbN0_dB, BER_theo_awgn, 'k--', 'LineWidth', 1.5);
grid on;
xlabel('SNR = E_b / N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('16-QAM BER Performance over Rayleigh Flat Fading Channel');
legend('16-QAM Rayleigh Flat Fading (Theoretical)', ...
       '16-QAM Rayleigh Flat Fading (Simulated)', ...
       '16-QAM AWGN Reference (Theoretical)', ...
       'Location', 'southwest');
xlim([EbN0_dB(1) EbN0_dB(end)]);
ylim([1e-5 1]);

%% 6. Plot 2: Received Constellation Before & After Channel Inversion (20 dB)
if ~isempty(rx_eq_20dB)
    figure('Name', 'Part 2: 16-QAM Channel Inversion at 20 dB', 'Color', 'w');

    % Subplot (a): Before Channel Compensation
    subplot(1, 2, 1);
    hold on; grid on; box on;
    plot(real(rx_raw_20dB), imag(rx_raw_20dB), '.', 'Color', [0.55 0.55 0.55], 'MarkerSize', 5);
    plot([-8 8], [0 0], 'k-', 'LineWidth', 1);
    plot([0 0], [-8 8], 'k-', 'LineWidth', 1);
    axis([-8 8 -8 8]);
    axis square;
    xlabel('In-Phase I');
    ylabel('Quadrature Q');
    title('Before Channel Inversion (y_k = h_k x_k + n_k, 20 dB)');

    % Subplot (b): After Channel Inversion (y_k / h_k)
    subplot(1, 2, 2);
    hold on; grid on; box on;
    plot(real(rx_eq_20dB), imag(rx_eq_20dB), '.', 'Color', [0.35 0.60 0.90], 'MarkerSize', 5);
    plot([-4.5 4.5], [0 0], 'k-', 'LineWidth', 1.2);
    plot([0 0], [-4.5 4.5], 'k-', 'LineWidth', 1.2);
    plot([-4.5 4.5], [2 2], 'r--', 'LineWidth', 1);
    plot([-4.5 4.5], [-2 -2], 'r--', 'LineWidth', 1);
    plot([2 2], [-4.5 4.5], 'r--', 'LineWidth', 1);
    plot([-2 -2], [-4.5 4.5], 'r--', 'LineWidth', 1);
    levels = [-3, -1, 1, 3];
    [I_mesh, Q_mesh] = meshgrid(levels, levels);
    plot(I_mesh(:), Q_mesh(:), 'rx', 'MarkerSize', 9, 'LineWidth', 1.8);
    axis([-4.5 4.5 -4.5 4.5]);
    axis square;
    set(gca, 'XTick', -3:1:3, 'YTick', -3:1:3);
    xlabel('In-Phase I');
    ylabel('Quadrature Q');
    title('After Channel Inversion (y_k / h_k, E_b/N_0 = 20 dB)');
end
