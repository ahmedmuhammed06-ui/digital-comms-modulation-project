%% Digital Communications - Project Part 4 (Section 1)
%  BPSK with a (7,4) Hamming Code over AWGN Channel
%  Eb/N0 refers strictly to Energy per Information Bit
%  Compatible with MATLAB R2015a (Uses 'encode'/'decode' if available,
%  with automatic pure-MATLAB fallback if Communications Toolbox is absent)

clear; clc; close all;

%% 1. Simulation & (7,4) Hamming Code Parameters
n_code        = 7;                          % Codeword length n
k_code        = 4;                          % Information message length k
Rc            = k_code / n_code;            % Code rate Rc = 4/7
d_min         = 3;                          % Minimum Hamming distance of (7,4) Hamming code
t_corr        = floor((d_min - 1) / 2);     % Single-error correcting capability: t = 1

num_blocks    = 7.5e5;                      % Number of 4-bit message blocks per Eb/N0
num_info_bits = num_blocks * k_code;        % 3,000,000 information bits
num_code_bits = num_blocks * n_code;        % 5,250,000 coded channel bits
EbN0_dB       = 0:1:10;                     % Eb/N0 (energy per information bit) in dB

% Energy normalization (Eb = energy per INFORMATION bit):
%   Uncoded BPSK symbol energy:  Es_uncoded = Eb = 1
%   Coded BPSK symbol energy:    Ec_coded   = Rc * Eb = (4/7) * Eb
Eb = 1;
Ec = Rc * Eb;

%% 2. Check for MATLAB 'encode' / 'decode' (Communications Toolbox) & Setup Fallback
use_builtin_codec = false;
try
    test_c = encode([1; 0; 1; 1], n_code, k_code, 'hamming/binary');
    test_d = decode(test_c, n_code, k_code, 'hamming/binary');
    if isequal(test_d, [1; 0; 1; 1])
        use_builtin_codec = true;
    end
catch
    use_builtin_codec = false;
end

% Systematic (7,4) Hamming matrices G = [P | I_4] and H = [I_3 | P'] (for fallback)
P_mat = [1 1 0; ...
         0 1 1; ...
         1 1 1; ...
         1 0 1];
G_mat = [P_mat, eye(4)];
H_mat = [eye(3), P_mat.'];

syn_weights = [4; 2; 1];
col_syn_id  = H_mat.' * syn_weights;
err_col_lut = zeros(n_code, 1);
for c_idx = 1:n_code
    err_col_lut(col_syn_id(c_idx)) = c_idx;
end

%% 3. Monte Carlo Simulation Loop (Coded BPSK vs. Uncoded BPSK at Same Eb/N0)
num_snr          = length(EbN0_dB);
BER_sim_hamming  = zeros(1, num_snr);
BER_sim_uncoded  = zeros(1, num_snr);

% Generate random information bit stream
tx_info_bits = randi([0 1], num_info_bits, 1);

% Encode information bits with (7,4) Hamming code
if use_builtin_codec
    tx_coded_bits = encode(tx_info_bits, n_code, k_code, 'hamming/binary');
else
    msg_mat       = reshape(tx_info_bits, k_code, num_blocks).';
    code_mat      = mod(msg_mat * G_mat, 2);
    tx_coded_bits = reshape(code_mat.', num_code_bits, 1);
end

% BPSK Mapper (Part 1 Figure 2: 0 -> -sqrt(E), 1 -> +sqrt(E))
s_coded   = sqrt(Ec) * (2 * tx_coded_bits - 1);     % Coded BPSK symbols (energy Ec = 4/7)
s_uncoded = sqrt(Eb) * (2 * tx_info_bits  - 1);     % Uncoded BPSK symbols (energy Eb = 1)

for idx = 1:num_snr
    % Noise PSD N0 from information-bit Eb/N0
    EbN0_lin = 10^(EbN0_dB(idx) / 10);
    N0       = Eb / EbN0_lin;
    sigma    = sqrt(N0 / 2);                        % Real baseband AWGN std dev

    % --- A) Coded BPSK with (7,4) Hamming Code ---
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

%% 4. Theoretical BER Curves (Uncoded BPSK & Exact Hard-Decoded (7,4) Hamming)
EbN0_lin_vec = 10.^(EbN0_dB / 10);

% Theoretical Uncoded BPSK BER
BER_theo_uncoded = 0.5 * erfc(sqrt(EbN0_lin_vec));

% Channel coded-bit crossover probability p for BPSK at Ec = (4/7) * Eb
p_ch = 0.5 * erfc(sqrt(Rc * EbN0_lin_vec));

% Exact closed-form decoded BER for perfect (7,4) Hamming code on BSC(p_ch)
BER_theo_hamming = 9  * (p_ch.^2) .* ((1 - p_ch).^5) ...
                 + 19 * (p_ch.^3) .* ((1 - p_ch).^4) ...
                 + 16 * (p_ch.^4) .* ((1 - p_ch).^3) ...
                 + 12 * (p_ch.^5) .* ((1 - p_ch).^2) ...
                 + 7  * (p_ch.^6) .* (1 - p_ch) ...
                 +      (p_ch.^7);

%% 5. Print Summary & Answers in Command Window
fprintf('\n================================================================================\n');
fprintf('  BPSK with (7,4) Hamming Code (d_min = %d, t = %d, Rate = %d/%d)\n', ...
    d_min, t_corr, k_code, n_code);
if use_builtin_codec
    fprintf('  Codec Used: MATLAB built-in encode() / decode()\n');
else
    fprintf('  Codec Used: Systematic (7,4) Hamming matrix syndrome codec\n');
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
figure('Name', 'Part 4: BPSK with (7,4) Hamming Code vs. Uncoded BPSK', 'Color', 'w');
semilogy(EbN0_dB, BER_theo_uncoded, 'k--', 'LineWidth', 1.6);
hold on;
semilogy(EbN0_dB, BER_sim_uncoded,  'ks',  'LineWidth', 1.4, 'MarkerSize', 6);
semilogy(EbN0_dB, BER_theo_hamming, 'b-',  'LineWidth', 2.0);
semilogy(EbN0_dB, BER_sim_hamming,  'ro',  'LineWidth', 1.5, 'MarkerSize', 6, ...
         'MarkerFaceColor', 'r');
grid on;
xlabel('E_b / N_0 (dB)  [E_b = Energy per Information Bit]');
ylabel('Bit Error Rate (BER)');
title('BER Performance of BPSK with (7,4) Hamming Code vs. Uncoded BPSK');
legend('Uncoded BPSK (Theoretical)', ...
       'Uncoded BPSK (Simulated)', ...
       'BPSK + (7,4) Hamming (Theoretical Hard-Decision)', ...
       'BPSK + (7,4) Hamming (Simulated)', ...
       'Location', 'southwest');
xlim([EbN0_dB(1) EbN0_dB(end)]);
ylim([1e-6 1]);
