%% Digital Communications - Project Part 4 (Section 2)
%  BPSK with a (15,11) Hamming Code over AWGN Channel
%  Eb/N0 refers strictly to Energy per Information Bit
%  Compatible with MATLAB R2015a (Uses 'encode'/'decode' if available,
%  with automatic pure-MATLAB fallback if Communications Toolbox is absent)

clear; clc; close all;

%% 1. Simulation & (15,11) Hamming Code Parameters
n_code        = 15;                         % Codeword length n
k_code        = 11;                         % Information message length k
m_parity      = n_code - k_code;            % Parity bits m = 4
Rc            = k_code / n_code;            % Code rate Rc = 11/15
d_min         = 3;                          % Minimum Hamming distance of (15,11) Hamming code
t_corr        = floor((d_min - 1) / 2);     % Single-error correcting capability: t = 1

num_blocks    = 3e5;                        % Number of 11-bit message blocks per Eb/N0
num_info_bits = num_blocks * k_code;        % 3,300,000 information bits
num_code_bits = num_blocks * n_code;        % 4,500,000 coded channel bits
EbN0_dB       = 0:1:10;                     % Eb/N0 (energy per information bit) in dB

% Energy normalization (Eb = energy per INFORMATION bit):
%   Uncoded BPSK symbol energy:  Es_uncoded = Eb = 1
%   Coded BPSK symbol energy:    Ec_coded   = Rc * Eb = (11/15) * Eb
Eb = 1;
Ec = Rc * Eb;

%% 2. Check for MATLAB 'encode' / 'decode' (Communications Toolbox) & Setup Fallback
use_builtin_codec = false;
try
    test_msg = [1; 0; 1; 1; 0; 1; 0; 0; 1; 1; 0];
    test_c   = encode(test_msg, n_code, k_code, 'hamming/binary');
    test_d   = decode(test_c, n_code, k_code, 'hamming/binary');
    if isequal(test_d, test_msg)
        use_builtin_codec = true;
    end
catch
    use_builtin_codec = false;
end

% Systematic (15,11) Hamming matrices G = [P | I_11] and H = [I_4 | P'] (for fallback)
% Rows of P are all 11 non-zero 4-bit vectors with Hamming weight >= 2
P_mat = [0 0 1 1; ...
         0 1 0 1; ...
         0 1 1 0; ...
         0 1 1 1; ...
         1 0 0 1; ...
         1 0 1 0; ...
         1 0 1 1; ...
         1 1 0 0; ...
         1 1 0 1; ...
         1 1 1 0; ...
         1 1 1 1];
G_mat = [P_mat, eye(k_code)];
H_mat = [eye(m_parity), P_mat.'];

syn_weights = [8; 4; 2; 1];
col_syn_id  = H_mat.' * syn_weights;
err_col_lut = zeros(n_code, 1);
for c_idx = 1:n_code
    err_col_lut(col_syn_id(c_idx)) = c_idx;
end

%% 3. Monte Carlo Simulation Loop (Coded BPSK vs. Uncoded BPSK at Same Eb/N0)
num_snr         = length(EbN0_dB);
BER_sim_hamming = zeros(1, num_snr);
BER_sim_uncoded = zeros(1, num_snr);

% Generate random information bit stream
tx_info_bits = randi([0 1], num_info_bits, 1);

% Encode information bits with (15,11) Hamming code
if use_builtin_codec
    tx_coded_bits = encode(tx_info_bits, n_code, k_code, 'hamming/binary');
else
    msg_mat       = reshape(tx_info_bits, k_code, num_blocks).';
    code_mat      = mod(msg_mat * G_mat, 2);
    tx_coded_bits = reshape(code_mat.', num_code_bits, 1);
end

% BPSK Mapper (0 -> -sqrt(E), 1 -> +sqrt(E))
s_coded   = sqrt(Ec) * (2 * tx_coded_bits - 1);     % Coded BPSK symbols (energy Ec = 11/15)
s_uncoded = sqrt(Eb) * (2 * tx_info_bits  - 1);     % Uncoded BPSK symbols (energy Eb = 1)

for idx = 1:num_snr
    % Noise PSD N0 from information-bit Eb/N0
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    N0       = Eb / EbN0_lin;
    sigma    = sqrt(N0 / 2);                        % Real baseband AWGN std dev

    % --- A) Coded BPSK with (15,11) Hamming Code ---
    r_coded       = s_coded + sigma * randn(num_code_bits, 1);
    rx_coded_hard = double(r_coded >= 0);           % Hard BPSK demapper (threshold = 0)

    if use_builtin_codec
        rx_info_coded = decode(rx_coded_hard, n_code, k_code, 'hamming/binary');
    else
        rx_mat  = reshape(rx_coded_hard, n_code, num_blocks).';
        syn_mat = mod(rx_mat * H_mat.', 2);
        syn_dec = syn_mat * syn_weights;

        nz_rows = find(syn_dec > 0);
        if ~isempty(nz_rows)
            bad_cols    = err_col_lut(syn_dec(nz_rows));
            lin_err_idx = nz_rows + (bad_cols - 1) * num_blocks;
            rx_mat(lin_err_idx) = 1 - rx_mat(lin_err_idx);
        end

        dec_msg_mat   = rx_mat(:, (n_code - k_code + 1):n_code);
        rx_info_coded = reshape(dec_msg_mat.', num_info_bits, 1);
    end

    BER_sim_hamming(idx) = sum(rx_info_coded ~= tx_info_bits) / num_info_bits;

    % --- B) Uncoded BPSK Reference (same information bits & same Eb/N0) ---
    r_uncoded       = s_uncoded + sigma * randn(num_info_bits, 1);
    rx_info_uncoded = double(r_uncoded >= 0);

    BER_sim_uncoded(idx) = sum(rx_info_uncoded ~= tx_info_bits) / num_info_bits;
end

%% 4. Theoretical BER Curves (Uncoded BPSK & Hard-Decoded (15,11) Hamming)
EbN0_lin_vec = 10.^(EbN0_dB / 10);

% Theoretical Uncoded BPSK BER
BER_theo_uncoded = 0.5 * erfc(sqrt(EbN0_lin_vec));

% Channel coded-bit crossover probability p for BPSK at Ec = (11/15) * Eb
p_ch = 0.5 * erfc(sqrt(Rc * EbN0_lin_vec));

% Theoretical Hard-Decision Decoded BER for (15,11) Hamming Code:
% 0 or 1 error -> corrected; 2 errors -> always miscorrected to 3 bit errors;
% i >= 3 errors -> approximated by i bit errors per n-bit block.
BER_theo_hamming = (3 / n_code) * nchoosek(n_code, 2) * (p_ch.^2) .* ((1 - p_ch).^(n_code - 2));
for i_err = 3:n_code
    BER_theo_hamming = BER_theo_hamming + ...
        (i_err / n_code) * nchoosek(n_code, i_err) * (p_ch.^i_err) .* ((1 - p_ch).^(n_code - i_err));
end

%% 5. Print Summary & Answers in Command Window
fprintf('\n================================================================================\n');
fprintf('  BPSK with (15,11) Hamming Code (d_min = %d, t = %d, Rate = %d/%d)\n', ...
    d_min, t_corr, k_code, n_code);
if use_builtin_codec
    fprintf('  Codec Used: MATLAB built-in encode() / decode()\n');
else
    fprintf('  Codec Used: Systematic (15,11) Hamming matrix syndrome codec\n');
end
fprintf('================================================================================\n');
fprintf(' Eb/N0 (dB) | Coded Sim BER | Coded Theo BER | Uncoded Sim BER | Uncoded Theo\n');
fprintf('--------------------------------------------------------------------------------\n');
for idx = 1:num_snr
    fprintf('    %3d     |  %.5e  |  %.5e   |   %.5e   |  %.5e\n', ...
        EbN0_dB(idx), BER_sim_hamming(idx), BER_theo_hamming(idx), ...
        BER_sim_uncoded(idx), BER_theo_uncoded(idx));
end
fprintf('================================================================================\n');

%% 6. Plot BER vs. Eb/N0 (Information Bit Energy)
figure('Name', 'Part 4: BPSK with (15,11) Hamming Code vs. Uncoded BPSK', 'Color', 'w');
semilogy(EbN0_dB, BER_theo_uncoded, 'k--', 'LineWidth', 1.6);
hold on;
semilogy(EbN0_dB, BER_sim_uncoded,  'ks',  'LineWidth', 1.4, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_theo_hamming, 'b-',  'LineWidth', 2.0);
semilogy(EbN0_dB, BER_sim_hamming,  'ro',  'LineWidth', 1.5, 'MarkerSize', 6, ...
         'MarkerFaceColor', 'r');
grid on;
xlabel('E_b / N_0 (dB)  [E_b = Energy per Information Bit]');
ylabel('Bit Error Rate (BER)');
title('BER Performance of BPSK with (15,11) Hamming Code vs. Uncoded BPSK');
legend('Uncoded BPSK (Theoretical)', ...
       'Uncoded BPSK (Simulated)', ...
       'BPSK + (15,11) Hamming (Theoretical Hard-Decision)', ...
       'BPSK + (15,11) Hamming (Simulated)', ...
       'Location', 'southwest');
xlim([EbN0_dB(1) EbN0_dB(end)]);
ylim([1e-6 1]);