clear; clc; close all;
rng(1);                                    % repeatable results

EbNo_dB = 0:2:20;
EbNo    = 10.^(EbNo_dB/10);

%% Simulation: 2 channels x 2 coding cases
ber_flat_nc = simulate_ofdm_ber(EbNo_dB, 'flat',      false);
ber_flat_c  = simulate_ofdm_ber(EbNo_dB, 'flat',      true);
ber_sel_nc  = simulate_ofdm_ber(EbNo_dB, 'selective', false);
ber_sel_c   = simulate_ofdm_ber(EbNo_dB, 'selective', true);

%% Reference curves
th_ray  = theory_rayleigh_psk(EbNo_dB);    % uncoded BPSK over Rayleigh fading
th_awgn = 0.5*erfc(sqrt(EbNo));            % uncoded BPSK, no fading

% Rate 1/5 repetition: 5 coded bits per information bit, 256 bits (255 + 1 zero)
% per OFDM symbol, so energy per coded bit / No = (Eb/No) * 51/256.
Ec_No   = EbNo * 51/256;
maj5    = @(p) 10*p.^3.*(1-p).^2 + 5*p.^4.*(1-p) + p.^5;   % >= 3 of 5 copies wrong

% Selective: the 5 copies fade independently, each with BER pbar
pbar     = theory_rayleigh_psk(10*log10(Ec_No));
th_sel_c = maj5(pbar);

% Flat: the 5 copies share one fade, so average over |h|^2 ~ Exp(1)
th_flat_c = zeros(size(Ec_No));
for k = 1:numel(Ec_No)
    th_flat_c(k) = integral(@(u) exp(-u) .* maj5(0.5*erfc(sqrt(u*Ec_No(k)))), 0, Inf);
end

%% Figure: BER vs Eb/No, 4 cases
figure;
semilogy(EbNo_dB, ber_flat_nc, 'bo-', 'LineWidth', 1.5, 'MarkerSize', 7); hold on;
semilogy(EbNo_dB, ber_flat_c,  'bs--', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB, ber_sel_nc,  'r^-', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB, ber_sel_c,   'rv--', 'LineWidth', 1.5, 'MarkerSize', 7);
semilogy(EbNo_dB, th_ray,    'k-',  'LineWidth', 1.0);
semilogy(EbNo_dB, th_flat_c, 'b-',  'LineWidth', 0.8);
semilogy(EbNo_dB, th_sel_c,  'r-',  'LineWidth', 0.8);
semilogy(EbNo_dB, th_awgn,   'g:',  'LineWidth', 1.2);
grid on; xlabel('E_b/N_0 (dB)'); ylabel('BER'); ylim([1e-6 1]);
title('OFDM with BPSK (256 subcarriers): flat vs frequency-selective Rayleigh fading');
legend('Flat, no coding', 'Flat, rate 1/5 repetition', ...
       'Selective, no coding', 'Selective, rate 1/5 repetition', ...
       'Theory: uncoded (both channels)', 'Theory: flat, coded', ...
       'Theory: selective, coded', 'Theory: uncoded AWGN', 'Location', 'southwest');

save('ber_ofdm_bpsk.mat', 'EbNo_dB', 'ber_flat_nc', 'ber_flat_c', 'ber_sel_nc', ...
     'ber_sel_c', 'th_ray', 'th_flat_c', 'th_sel_c', 'th_awgn');
