%% Digital Communications - Project Part 1
%  16-QAM Baseband Equivalent System over AWGN Channel
%  Compatible with MATLAB R2015a (No Toolboxes Required)

clear; clc; close all;

%% 1. Simulation Parameters
k           = 4;                % Bits per 16-QAM symbol: log2(16) = 4
num_symbols = 1e6;              % Number of transmitted 16-QAM symbols
num_bits    = num_symbols * k;  % Total number of data bits (4,000,000 bits)
EbN0_dB     = -2:1:14;          % Eb/N0 range in dB

% Average Symbol Energy (Es) and Bit Energy (Eb) for levels {-3, -1, +1, +3}:
% E[I^2] = E[Q^2] = ((-3)^2 + (-1)^2 + (+1)^2 + (+3)^2) / 4 = 20 / 4 = 5
% Es = E[I^2] + E[Q^2] = 10,  Eb = Es / 4 = 2.5
Es = 10;
Eb = Es / k;

%% 2. The Mapper (Section 1.1 & Figure 2 Gray Constellation)
% Generate random binary input stream (column vector: num_bits x 1)
tx_bits = randi([0 1], num_bits, 1);

% Group into 4-bit rows: each row is [b0, b1, b2, b3] (num_symbols x 4)
bit_groups = reshape(tx_bits, k, num_symbols).';

b0 = bit_groups(:, 1);
b1 = bit_groups(:, 2);
b2 = bit_groups(:, 3);
b3 = bit_groups(:, 4);

% Gray Mapping from Figure 2:
%   b0 b1 -> I (In-Phase):    00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
%   b2 b3 -> Q (Quadrature):  00 -> -3,  01 -> -1,  11 -> +1,  10 -> +3
I_tx = (2 * b0 - 1) .* (3 - 2 * b1);
Q_tx = (2 * b2 - 1) .* (3 - 2 * b3);

% Transmitted baseband complex symbols (num_symbols x 1)
tx_symbols = I_tx + 1i * Q_tx;

%% 3. AWGN Channel, Demapper & BER Calculator (Sections 1.2 & 1.3)
num_snr        = length(EbN0_dB);
BER_sim        = zeros(1, num_snr);
rx_sample_12dB = [];

for idx = 1:num_snr
    % Convert Eb/N0 from dB to linear scale
    EbN0_lin = 10^(EbN0_dB(idx) / 10);

    % Noise PSD (N0) and standard deviation per real dimension (sigma = sqrt(N0/2))
    N0    = Eb / EbN0_lin;
    sigma = sqrt(N0 / 2);

    % Generate complex baseband AWGN using 'randn' (Section 1.2)
    noise = sigma * (randn(num_symbols, 1) + 1i * randn(num_symbols, 1));

    % Channel output
    rx_symbols = tx_symbols + noise;

    % Save 2000 received symbols at Eb/N0 = 12 dB for constellation plot
    if EbN0_dB(idx) == 12
        rx_sample_12dB = rx_symbols(1:2000);
    end

    % Demapper (Section 1.3): Decide on transmitted symbol first
    % Minimum-distance (ML) decision boundaries on I and Q are at -2, 0, +2
    r_I = real(rx_symbols);
    r_Q = imag(rx_symbols);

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

    decided_symbols = I_hat + 1i * Q_hat; %#ok<NASGU>

    % Demap decided symbols back to bits [b0_hat, b1_hat, b2_hat, b3_hat]
    b0_hat = double(I_hat > 0);
    b1_hat = double(abs(I_hat) == 1);
    b2_hat = double(Q_hat > 0);
    b3_hat = double(abs(Q_hat) == 1);

    % Reconstruct output bit stream and compare with input bit stream
    rx_bit_groups = [b0_hat, b1_hat, b2_hat, b3_hat];
    rx_bits       = reshape(rx_bit_groups.', num_bits, 1);

    BER_sim(idx) = sum(rx_bits ~= tx_bits) / num_bits;
end

%% 4. Theoretical BER for Gray-Coded 16-QAM (Section 1.4)
EbN0_lin_vec = 10.^(EbN0_dB / 10);
arg          = sqrt(0.4 * EbN0_lin_vec);    % sqrt((2/5) * Eb/N0)

% Exact closed-form Gray-coded 16-QAM BER over AWGN
BER_theo_exact = (3/8) * erfc(arg) + (1/4) * erfc(3 * arg) - (1/8) * erfc(5 * arg);

% Tight high-SNR Gray approximation: (3/8) * erfc(sqrt(0.4 * Eb/N0))
BER_theo_approx = (3/8) * erfc(arg);

%% 5. Print Numerical Summary in Command Window
fprintf('======================================================================\n');
fprintf(' Eb/N0 (dB) |  Simulated BER  | Theoretical (Exact) | Tight Approx.\n');
fprintf('----------------------------------------------------------------------\n');
for idx = 1:num_snr
    fprintf('    %3d     |   %.5e   |     %.5e     |   %.5e\n', ...
        EbN0_dB(idx), BER_sim(idx), BER_theo_exact(idx), BER_theo_approx(idx));
end
fprintf('======================================================================\n');

%% 6. Plot 1: 16-QAM BER vs. Eb/N0 (Simulated vs. Theoretical)
figure('Name', '16-QAM BER vs Eb/N0', 'Color', 'w');
semilogy(EbN0_dB, BER_theo_exact, 'b-', 'LineWidth', 2);
hold on;
semilogy(EbN0_dB, BER_theo_approx, 'k--', 'LineWidth', 1.5);
semilogy(EbN0_dB, BER_sim, 'ro', 'LineWidth', 1.5, 'MarkerSize', 6, 'MarkerFaceColor', 'r');
grid on;
xlabel('E_b / N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('16-QAM BER vs. E_b/N_0 over Baseband AWGN Channel');
legend('Theoretical BER (Exact)', ...
       'Theoretical Tight Approx.: (3/8) erfc(sqrt(0.4 E_b/N_0))', ...
       'Simulated BER (Monte Carlo)', ...
       'Location', 'southwest');
xlim([EbN0_dB(1) EbN0_dB(end)]);
ylim([1e-6 1]);

%% 7. Plot 2: 16-QAM Constellation & Decision Boundaries
figure('Name', '16-QAM Constellation', 'Color', 'w');

% Subplot (a): Ideal Constellation with Figure 2 Bit Mapping
subplot(1, 2, 1);
hold on; grid on; box on;
plot([-4 4], [0 0], 'k-', 'LineWidth', 1.2);
plot([0 0], [-4 4], 'k-', 'LineWidth', 1.2);
plot([-4 4], [2 2], 'r--', 'LineWidth', 1);
plot([-4 4], [-2 -2], 'r--', 'LineWidth', 1);
plot([2 2], [-4 4], 'r--', 'LineWidth', 1);
plot([-2 -2], [-4 4], 'r--', 'LineWidth', 1);

levels      = [-3, -1, 1, 3];
gray_labels = {'00', '01', '11', '10'};
for i_idx = 1:4
    for q_idx = 1:4
        I_pt = levels(i_idx);
        Q_pt = levels(q_idx);
        plot(I_pt, Q_pt, 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
        lbl = [gray_labels{i_idx}, ' ', gray_labels{q_idx}];
        text(I_pt, Q_pt + 0.35, lbl, 'HorizontalAlignment', 'center', 'FontSize', 8);
    end
end
axis([-4 4 -4 4]);
axis square;
set(gca, 'XTick', -3:1:3, 'YTick', -3:1:3);
xlabel('In-Phase I  (b_0 b_1)');
ylabel('Quadrature Q  (b_2 b_3)');
title('Ideal 16-QAM Constellation (Figure 2)');

% Subplot (b): Noisy Received Constellation at Eb/N0 = 12 dB
if ~isempty(rx_sample_12dB)
    subplot(1, 2, 2);
    hold on; grid on; box on;
    plot(real(rx_sample_12dB), imag(rx_sample_12dB), '.', 'Color', [0.4 0.6 0.9], 'MarkerSize', 5);
    plot([-4 4], [0 0], 'k-', 'LineWidth', 1.2);
    plot([0 0], [-4 4], 'k-', 'LineWidth', 1.2);
    plot([-4 4], [2 2], 'r--', 'LineWidth', 1);
    plot([-4 4], [-2 -2], 'r--', 'LineWidth', 1);
    plot([2 2], [-4 4], 'r--', 'LineWidth', 1);
    plot([-2 -2], [-4 4], 'r--', 'LineWidth', 1);
    [I_mesh, Q_mesh] = meshgrid(levels, levels);
    plot(I_mesh(:), Q_mesh(:), 'rx', 'MarkerSize', 9, 'LineWidth', 1.8);
    axis([-4 4 -4 4]);
    axis square;
    set(gca, 'XTick', -3:1:3, 'YTick', -3:1:3);
    xlabel('In-Phase I');
    ylabel('Quadrature Q');
    title('Received Symbols at E_b/N_0 = 12 dB');
end
