%% Digital Communications - Project Part 3
%  OFDM System Simulation for 16-QAM Modulation
%  4 Scenarios: (Rayleigh Flat vs. Frequency-Selective) x (Uncoded vs. Rate-1/5 Coded)
%  Compatible with MATLAB R2015a (No Toolboxes Required)

clear; clc; close all;

%% 1. OFDM & 16-QAM System Parameters
N_fft          = 256;               % IFFT / FFT size (Item 4)
N_cp           = 64;                % Cyclic extension (CP) length = N_fft / 4
k              = 4;                 % Bits per 16-QAM symbol: log2(16) = 4
Es             = 10;                % 16-QAM average symbol energy for {-3,-1,+1,+3}

% Interleaver dimensions for 16-QAM (Item 2): 32 x 32 = 1024 bits per OFDM symbol
int_rows       = 32;
int_cols       = 32;
bits_per_ofdm  = N_fft * k;         % 256 * 4 = 1024 coded bits per OFDM symbol

% Rate 1/5 Repetition Code parameters for 16-QAM (Item 1):
% 204 data bits * 5 = 1020 encoded bits + 4 padded zeros = 1024 mapper input bits
rep_factor     = 5;
data_per_coded = floor(bits_per_ofdm / rep_factor);             % 204 data bits
pad_zeros      = bits_per_ofdm - data_per_coded * rep_factor;   % 4 zeros

% Precompute 32x32 block interleaver permutation index:
% Write bits row-by-row into 32x32 matrix, read out column-by-column
idx_matrix      = reshape(1:bits_per_ofdm, int_cols, int_rows).';
interleaver_idx = idx_matrix(:);

% Simulation SNR = Eb/N0 range and Monte Carlo batch settings
SNR_dB         = 0:2:30;
num_snr        = length(SNR_dB);
num_batches    = 10;                % 10 batches * 500 = 5000 OFDM symbols per SNR
batch_ofdm     = 500;

% Set true for standard information-bit Eb/N0 (Eb = Es / (k * Rc));
% set false if comparing at fixed coded-bit energy (Eb = Es / k).
normalize_by_code_rate = true;

%% 2. Simulate the 4 Required 16-QAM OFDM Cases
%  Case 1: Rayleigh Flat Fading        - No Coding
%  Case 2: Rayleigh Flat Fading        - Rate 1/5 Repetition Code
%  Case 3: Frequency-Selective Fading  - No Coding
%  Case 4: Frequency-Selective Fading  - Rate 1/5 Repetition Code

BER_ofdm = zeros(4, num_snr);

case_names = { ...
    'Flat Fading - No Coding', ...
    'Flat Fading - Rate 1/5 Repetition Code', ...
    'Freq-Selective Fading - No Coding', ...
    'Freq-Selective Fading - Rate 1/5 Repetition Code' ...
};

for case_id = 1:4
    is_freq_sel = (case_id == 3) || (case_id == 4);
    use_coding  = (case_id == 2) || (case_id == 4);

    if use_coding
        N_data_sym = data_per_coded;    % 204 data bits per OFDM symbol
        if normalize_by_code_rate
            Rc = 1 / rep_factor;        % Rate 1/5 repetition code
        else
            Rc = 1;
        end
    else
        N_data_sym = bits_per_ofdm;     % 1024 data bits per OFDM symbol
        Rc         = 1;
    end

    % Energy per information bit Eb
    Eb = Es / (k * Rc);

    fprintf('Simulating Case %d/4: %s ...\n', case_id, case_names{case_id});

    for s_idx = 1:num_snr
        SNR_lin    = 10^(SNR_dB(s_idx) / 10);
        N0         = Eb / SNR_lin;
        sigma_n    = sqrt(N0 / 2);

        err_bits   = 0;
        total_bits = 0;

        for b_idx = 1:num_batches
            M = batch_ofdm;

            %% --- Transmitter ---
            % 1. Generate Data Bits & Optional Rate-1/5 Repetition Coding (Item 1)
            tx_data = randi([0 1], N_data_sym, M);

            if use_coding
                % Repeat each data bit 5 times consecutively, then pad 4 zeros
                tx_rep     = reshape(repmat(reshape(tx_data, 1, N_data_sym * M), rep_factor, 1), ...
                                     N_data_sym * rep_factor, M);
                coded_bits = [tx_rep; zeros(pad_zeros, M)];
            else
                coded_bits = tx_data;
            end

            % 2. 32x32 Block Interleaver (Item 2)
            interleaved_bits = coded_bits(interleaver_idx, :);

            % 3. 16-QAM Gray Mapper (Item 3 - same constellation as Part 1 & Part 2)
            bit_quads = reshape(interleaved_bits, k, N_fft * M);
            b0 = bit_quads(1, :);
            b1 = bit_quads(2, :);
            b2 = bit_quads(3, :);
            b3 = bit_quads(4, :);

            I_sym  = (2 * b0 - 1) .* (3 - 2 * b1);
            Q_sym  = (2 * b2 - 1) .* (3 - 2 * b3);
            X_freq = reshape(I_sym + 1i * Q_sym, N_fft, M);

            % 4. 256-Point IFFT (Item 4) - unitary scaling preserves symbol energy Es
            x_ifft = sqrt(N_fft) * ifft(X_freq, N_fft, 1);

            % Add Cyclic Extension / Cyclic Prefix
            x_cp = [x_ifft(end - N_cp + 1 : end, :); x_ifft];

            %% --- Channel & Receiver Front-End (Items 5 & 6) ---
            % Time-domain complex AWGN
            w_cp = sigma_n * (randn(N_fft + N_cp, M) + 1i * randn(N_fft + N_cp, M));

            if ~is_freq_sel
                % Item 5a: Rayleigh Flat Fading Channel (1 complex Rayleigh tap per OFDM symbol)
                h_flat  = sqrt(0.5) * (randn(1, M) + 1i * randn(1, M));
                y_cp    = bsxfun(@times, x_cp, h_flat) + w_cp;

                % Receiver: Remove Cyclic Extension -> 256-pt FFT -> Channel Equalization
                y_no_cp = y_cp(N_cp + 1 : end, :);
                Y_freq  = (1 / sqrt(N_fft)) * fft(y_no_cp, N_fft, 1);
                Z_eq    = bsxfun(@rdivide, Y_freq, h_flat);
            else
                % Item 5b: Frequency-Selective Rayleigh Fading Channel
                % Every sub-channel (subcarrier) independently faded in the frequency domain
                H_freq    = sqrt(0.5) * (randn(N_fft, M) + 1i * randn(N_fft, M));

                % Remove Cyclic Extension & apply 256-pt FFT
                x_no_cp   = x_cp(N_cp + 1 : end, :);
                w_no_cp   = w_cp(N_cp + 1 : end, :);
                X_rx_freq = (1 / sqrt(N_fft)) * fft(x_no_cp, N_fft, 1);
                W_rx_freq = (1 / sqrt(N_fft)) * fft(w_no_cp, N_fft, 1);

                % Apply independent Rayleigh fading per sub-channel in frequency domain
                Y_freq    = H_freq .* X_rx_freq + W_rx_freq;

                % Receiver 1-tap Frequency-Domain Zero-Forcing Equalization
                Z_eq      = Y_freq ./ H_freq;
            end

            %% --- Receiver Demapper, Deinterleaver & Decoder ---
            % 16-QAM Hard-Decision Demapper (thresholds at -2, 0, +2)
            z_vec = Z_eq(:);
            r_I   = real(z_vec);
            r_Q   = imag(z_vec);

            I_hat = zeros(N_fft * M, 1);
            I_hat(r_I < -2)            = -3;
            I_hat(r_I >= -2 & r_I < 0) = -1;
            I_hat(r_I >= 0  & r_I < 2) =  1;
            I_hat(r_I >= 2)            =  3;

            Q_hat = zeros(N_fft * M, 1);
            Q_hat(r_Q < -2)            = -3;
            Q_hat(r_Q >= -2 & r_Q < 0) = -1;
            Q_hat(r_Q >= 0  & r_Q < 2) =  1;
            Q_hat(r_Q >= 2)            =  3;

            b0_hat = double(I_hat > 0).';
            b1_hat = double(abs(I_hat) == 1).';
            b2_hat = double(Q_hat > 0).';
            b3_hat = double(abs(Q_hat) == 1).';

            rx_quads       = [b0_hat; b1_hat; b2_hat; b3_hat];
            rx_interleaved = reshape(rx_quads, bits_per_ofdm, M);

            % 32x32 Block Deinterleaver
            rx_coded = zeros(bits_per_ofdm, M);
            rx_coded(interleaver_idx, :) = rx_interleaved;

            % Repetition Decoder (Majority Vote) or Uncoded Output
            if use_coding
                % Discard the 4 padded tail zeros and majority-vote every 5 bits
                rx_valid  = rx_coded(1 : N_data_sym * rep_factor, :);
                rx_groups = reshape(rx_valid, rep_factor, N_data_sym * M);
                rx_data   = reshape(double(sum(rx_groups, 1) >= 3), N_data_sym, M);
            else
                rx_data = rx_coded;
            end

            % Accumulate Bit Errors
            err_bits   = err_bits + sum(rx_data(:) ~= tx_data(:));
            total_bits = total_bits + numel(tx_data);
        end

        BER_ofdm(case_id, s_idx) = err_bits / total_bits;
    end
end

%% 3. Theoretical Uncoded Rayleigh 16-QAM Reference Curve
SNR_lin_vec = 10.^(SNR_dB / 10);
c1 = 0.4 * SNR_lin_vec;
c2 = 3.6 * SNR_lin_vec;
c3 = 10.0 * SNR_lin_vec;
BER_theo_uncoded = 0.5 ...
    - (3/8) * sqrt(c1 ./ (1 + c1)) ...
    - (1/4) * sqrt(c2 ./ (1 + c2)) ...
    + (1/8) * sqrt(c3 ./ (1 + c3));

%% 4. Print Numerical Summary Table in Command Window
fprintf('\n=====================================================================================\n');
fprintf(' SNR(dB) | Flat Uncoded |  Flat Coded  | FreqSel Uncoded | FreqSel Coded (Rate 1/5)\n');
fprintf('-------------------------------------------------------------------------------------\n');
for s_idx = 1:num_snr
    fprintf('   %3d   |  %.4e  |  %.4e  |   %.4e    |       %.4e\n', ...
        SNR_dB(s_idx), BER_ofdm(1, s_idx), BER_ofdm(2, s_idx), ...
        BER_ofdm(3, s_idx), BER_ofdm(4, s_idx));
end
fprintf('=====================================================================================\n');

%% 5. Plot 1: All 4 Required 16-QAM OFDM Cases on One Graph
figure('Name', 'Part 3: OFDM 16-QAM BER (All 4 Scenarios)', 'Color', 'w');
semilogy(SNR_dB, BER_ofdm(1, :), 'bo-',  'LineWidth', 1.6, 'MarkerSize', 6);
hold on;
semilogy(SNR_dB, BER_ofdm(2, :), 'rs--', 'LineWidth', 1.6, 'MarkerSize', 6);
semilogy(SNR_dB, BER_ofdm(3, :), 'kd-.', 'LineWidth', 1.5, 'MarkerSize', 6);
semilogy(SNR_dB, BER_ofdm(4, :), '^-',   'LineWidth', 1.8, 'MarkerSize', 6, ...
         'Color', [0.05 0.55 0.20], 'MarkerFaceColor', [0.05 0.55 0.20]);
grid on;
xlabel('SNR = E_b / N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('OFDM 16-QAM BER Performance: Flat vs. Freq-Selective & Coded vs. Uncoded');
legend('Flat Fading - No Coding', ...
       'Flat Fading - Rate 1/5 Repetition', ...
       'Freq-Selective - No Coding', ...
       'Freq-Selective - Rate 1/5 Repetition', ...
       'Location', 'southwest');
xlim([SNR_dB(1) SNR_dB(end)]);
ylim([1e-6 1]);

%% 6. Plot 2: Side-by-Side Channel Comparison (Flat vs. Frequency-Selective)
figure('Name', 'Part 3: OFDM 16-QAM Channel Breakdown', 'Color', 'w');

% Subplot (a): Rayleigh Flat Fading
subplot(1, 2, 1);
semilogy(SNR_dB, BER_theo_uncoded, 'k:', 'LineWidth', 1.5);
hold on;
semilogy(SNR_dB, BER_ofdm(1, :), 'bo-', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_ofdm(2, :), 'rs--', 'LineWidth', 1.5, 'MarkerSize', 5);
grid on;
xlabel('SNR = E_b / N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('(a) OFDM 16-QAM: Rayleigh Flat Fading');
legend('Theoretical Uncoded', 'No Coding', 'Rate 1/5 Repetition', 'Location', 'southwest');
xlim([SNR_dB(1) SNR_dB(end)]);
ylim([1e-6 1]);

% Subplot (b): Frequency-Selective Fading
subplot(1, 2, 2);
semilogy(SNR_dB, BER_theo_uncoded, 'k:', 'LineWidth', 1.5);
hold on;
semilogy(SNR_dB, BER_ofdm(3, :), 'kd-.', 'LineWidth', 1.5, 'MarkerSize', 5);
semilogy(SNR_dB, BER_ofdm(4, :), '^-', 'LineWidth', 1.8, 'MarkerSize', 5, ...
         'Color', [0.05 0.55 0.20], 'MarkerFaceColor', [0.05 0.55 0.20]);
grid on;
xlabel('SNR = E_b / N_0 (dB)');
ylabel('Bit Error Rate (BER)');
title('(b) OFDM 16-QAM: Frequency-Selective Fading');
legend('Theoretical Uncoded', 'No Coding', 'Rate 1/5 Repetition', 'Location', 'southwest');
xlim([SNR_dB(1) SNR_dB(end)]);
ylim([1e-6 1]);
