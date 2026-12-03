%% Assignment 2 - Exercise 2 - CDMA
clear; clc; close all;
rng(1);                                   % reproducible results

N = 12;                                   % spreading sequence length
EbN0_dB_sim = 0:8;                        % simulation points (1 dB steps)
EbN0_dB_an  = 0:0.05:20;                  % analytical curves
EbN0_an     = 10.^(EbN0_dB_an / 10);
target_err  = 100;                        % minimum number of bit errors per point
p_vec       = [0, 2, 4, 12];

pam = @(EbN0) 0.5 * erfc(sqrt(EbN0));     % analytical 2-PAM bit error probability

%% Part 1 - 2-PAM (Q1-Q3)
% Q1: analytical bit error probability, 0-12 dB
EbN0_dB_q1 = 0:0.05:12;
figure(6); set(gcf, 'Name', 'Figure 6');
semilogy(EbN0_dB_q1, pam(10.^(EbN0_dB_q1 / 10)), 'b-', 'LineWidth', 1.8);
grid on; xlim([0 12]); ylim([1e-9 1]);
xlabel('E_b/N_0 [dB]'); ylabel('Bit error probability P_b(e)');
title('2-PAM - Analytical BER');

% Monte Carlo simulation (at least 100 errors per point)
[ber_pam, bits_pam] = sim_2pam(EbN0_dB_sim, target_err);

% Q2: simulated and analytical curves on the same graph
figure(7); set(gcf, 'Name', 'Figure 7');
semilogy(EbN0_dB_q1, pam(10.^(EbN0_dB_q1 / 10)), 'b-', 'LineWidth', 1.8); hold on;
semilogy(EbN0_dB_sim, ber_pam, 'ro', 'MarkerSize', 7, 'LineWidth', 1.3);
grid on; xlim([0 12]); ylim([1e-9 1]);
xlabel('E_b/N_0 [dB]'); ylabel('BER');
legend('Analytical', 'Simulation (\geq 100 errors per point)', 'Location', 'southwest');
title('2-PAM - Analytical and simulated BER');

%% Spreading sequences
% c1: random binary sequence of length N = 12, drawn once and then kept fixed for the
% whole exercise (among the sequences for which partners with p = 0, 2, 4, 12 exist
% also in the uplink case)
c1_bin = [1 1 1 0 1 1 0 0 0 1 1 1];
c1 = 2 * c1_bin - 1;                       % bipolar: 0 -> -1, 1 -> +1

% Downlink pairs: c2 obtained from c1 by flipping (N - p)/2 randomly chosen chips,
% so that the zero-shift correlation c1'*c2' is exactly p
c2_dl_bin = [1 0 1 0 1 0 1 1 1 1 0 1;      % p = 0
             1 0 0 0 1 1 0 0 0 0 0 0;      % p = 2
             0 1 0 0 1 1 1 0 0 0 1 1;      % p = 4
             1 1 1 0 1 1 0 0 0 1 1 1];     % p = 12 (c2 = c1)

% Uplink pairs: c2 randomly selected (exhaustive search over the 2^12 sequences) among
% those whose maximum periodic cross-correlation magnitude with c1 is exactly p
c2_ul_bin = [0 1 0 1 0 1 0 1 0 1 0 1;      % p = 0
             0 1 0 1 0 0 0 1 0 1 0 1;      % p = 2
             0 0 1 1 1 1 0 1 1 1 0 1;      % p = 4
             0 1 1 1 1 1 1 0 1 1 0 0];     % p = 12 (cyclic shift of c1)

% Report the sequences and their correlations (Tables 1 and 2)
fprintf('c1 = %s\n\n', sprintf('%d', c1_bin));
fprintf('Table 1 - Downlink pairs\n');
for k = 1:numel(p_vec)
    c2 = 2 * c2_dl_bin(k, :) - 1;
    p_check = c1 * c2';
    assert(p_check == p_vec(k), 'Wrong downlink pair');
    fprintf('  p = %2d: c2 = %s   (c1''*c2'' = %d)\n', p_vec(k), sprintf('%d', c2_dl_bin(k, :)), p_check);
end
fprintf('\nTable 2 - Uplink pairs, R(tau) = sum_n c1''(n) c2''((n - tau) mod N), tau = 0, ..., %d\n', N - 1);
R_ul = zeros(numel(p_vec), N);
for k = 1:numel(p_vec)
    c2 = 2 * c2_ul_bin(k, :) - 1;
    R_ul(k, :) = cyc_xcorr(c1, c2);
    assert(max(abs(R_ul(k, :))) == p_vec(k), 'Wrong uplink pair');
    M = sum(abs(R_ul(k, :)) == p_vec(k)) * (1 + (p_vec(k) == 0));
    fprintf('  p = %2d: c2 = %s   R = %s   (worst-case multiplicity M = %d)\n', ...
        p_vec(k), sprintf('%d', c2_ul_bin(k, :)), mat2str(R_ul(k, :)), M);
end
fprintf('\n');

%% Part 2 - Single-user DSSS (Q4-Q6)
[ber_dsss, bits_dsss] = sim_cdma(c1, [], false, EbN0_dB_sim, target_err);

% Q4-Q5: analytical (2-PAM) and simulated curves
figure(8); set(gcf, 'Name', 'Figure 8');
semilogy(EbN0_dB_an, pam(EbN0_an), 'b-', 'LineWidth', 1.8); hold on;
semilogy(EbN0_dB_sim, ber_dsss, 'ro', 'MarkerSize', 7, 'LineWidth', 1.3);
grid on; xlim([0 12]); ylim([1e-9 1]);
xlabel('E_b/N_0 [dB]'); ylabel('BER');
legend('Analytical (2-PAM)', 'Simulation DSSS, N = 12', 'Location', 'southwest');
title('Single-user DSSS, N = 12');

%% Part 3 - CDMA downlink (Q7-Q15)
ber_dl = zeros(numel(p_vec), numel(EbN0_dB_sim));
for k = 1:numel(p_vec)
    c2 = 2 * c2_dl_bin(k, :) - 1;
    p = c1 * c2';                                         % Q7: zero-shift correlation
    ber_dl(k, :) = sim_cdma(c1, c2, false, EbN0_dB_sim, target_err);
    y_ex = pe_exact(p, N, EbN0_an);                       % Q8
    y_ap = pe_approx(p, N, EbN0_an);                      % Q9
    plot_case(8 + k, EbN0_dB_an, pam(EbN0_an), y_ex, y_ap, EbN0_dB_sim, ber_dl(k, :), ...
        sprintf('CDMA downlink, 2 users, N = %d, p = %d', N, p));   % Q10-Q13 (Figures 9-12)
end

% Summary figure for Q15 (Figure 13)
plot_summary(13, EbN0_dB_an, EbN0_an, pam, num2cell(p_vec), N, EbN0_dB_sim, ber_dl, p_vec, ...
    'CDMA downlink, 2 users, N = 12 - impact of p');

%% Part 4 - CDMA uplink (Q16-Q23)
ber_ul = zeros(numel(p_vec), numel(EbN0_dB_sim));
for k = 1:numel(p_vec)
    c2 = 2 * c2_ul_bin(k, :) - 1;
    ber_ul(k, :) = sim_cdma(c1, c2, true, EbN0_dB_sim, target_err);
    y_ex = pe_exact(R_ul(k, :), N, EbN0_an);              % Q17
    y_ap = pe_approx(R_ul(k, :), N, EbN0_an);             % Q18
    plot_case(13 + k, EbN0_dB_an, pam(EbN0_an), y_ex, y_ap, EbN0_dB_sim, ber_ul(k, :), ...
        sprintf('CDMA uplink, 2 users, N = %d, p = %d', N, p_vec(k)));   % Q19-Q22 (Figures 14-17)
end

% Summary figure for Q23 (Figure 18)
plot_summary(18, EbN0_dB_an, EbN0_an, pam, num2cell(R_ul, 2)', N, EbN0_dB_sim, ber_ul, p_vec, ...
    'CDMA uplink, 2 users, N = 12 - impact of p');

%% Simulated BER of all scenarios (not included in the report)
BER_table = array2table([EbN0_dB_sim', pam(10.^(EbN0_dB_sim' / 10)), ber_pam', ber_dsss', ber_dl', ber_ul'], ...
    'VariableNames', {'EbN0_dB', 'PAM_analytic', 'PAM_sim', 'DSSS_sim', ...
    'DL_p0', 'DL_p2', 'DL_p4', 'DL_p12', 'UL_p0', 'UL_p2', 'UL_p4', 'UL_p12'});
fprintf('Simulated BER\n');
disp(BER_table);

%% Save the figures as Figure6.png ... Figure18.png
for f = 6:18
    exportgraphics(figure(f), sprintf('Figure%d.png', f), 'Resolution', 300);
end

%% Local functions
function [ber, nbits] = sim_2pam(EbN0_dB, target_err)
% Monte Carlo simulation of 2-PAM (0 -> -1, 1 -> +1, Eb = 1) with sign decision
    Eb = 1;
    block = 1e4;
    ber = zeros(size(EbN0_dB));
    nbits = zeros(size(EbN0_dB));
    for k = 1:numel(EbN0_dB)
        N0 = Eb / 10^(EbN0_dB(k) / 10);
        sigma = sqrt(N0 / 2);
        err = 0; tot = 0;
        while err < target_err
            b = randi([0 1], block, 1);
            x = 2 * b - 1;                          % binary labeling
            r = x + sigma * randn(block, 1);        % AWGN
            b_hat = r > 0;                          % minimum-distance (sign) decision
            err = err + sum(b_hat ~= b);
            tot = tot + block;
        end
        ber(k) = err / tot;
        nbits(k) = tot;
    end
end

function [ber, nbits] = sim_cdma(c1, c2, uplink, EbN0_dB, target_err)
% Monte Carlo simulation of the U1 receiver (projection onto c1' and sign decision).
% c2 = []      -> single-user DSSS
% uplink false -> downlink: chips and bits of the two users aligned
% uplink true  -> uplink: U2 delayed by a cyclic shift uniform in {0, ..., N-1}, new for each bit
    N = numel(c1);
    Eb = N;                                         % N chips of unit energy per bit
    block = 1e4;
    if ~isempty(c2)
        S = zeros(N, N);                            % row t+1: c2 cyclically delayed by t chips
        for t = 0:N-1
            S(t + 1, :) = circshift(c2, t);
        end
    end
    ber = zeros(size(EbN0_dB));
    nbits = zeros(size(EbN0_dB));
    for k = 1:numel(EbN0_dB)
        N0 = Eb / 10^(EbN0_dB(k) / 10);
        sigma = sqrt(N0 / 2);                       % noise standard deviation per chip
        err = 0; tot = 0;
        while err < target_err
            b1 = randi([0 1], block, 1);
            r = (2 * b1 - 1) * c1 + sigma * randn(block, N);       % U1 signal + noise
            if ~isempty(c2)
                x2 = 2 * randi([0 1], block, 1) - 1;                % U2 bits
                if uplink
                    t = randi([0 N-1], block, 1);
                else
                    t = zeros(block, 1);
                end
                r = r + x2 .* S(t + 1, :);                          % U2 signal
            end
            z = r * c1';                                            % despreading
            b_hat = z > 0;                                          % sign decision
            err = err + sum(b_hat ~= b1);
            tot = tot + block;
        end
        ber(k) = err / tot;
        nbits(k) = tot;
    end
end

function R = cyc_xcorr(c1, c2)
% R(tau) = sum_n c1(n) c2((n - tau) mod N), tau = 0, ..., N-1 (U2 delayed by tau chips)
    N = numel(c1);
    R = zeros(1, N);
    for t = 0:N-1
        R(t + 1) = c1 * circshift(c2, t)';
    end
end

function Pe = pe_exact(R, N, EbN0)
% Exact BER: average over the equally likely correlation values R (one value in the
% downlink, N values in the uplink) and over the two equally likely bits of U2
    Pe = zeros(size(EbN0));
    for r = R(:)'
        Pe = Pe + 0.25 * (erfc(sqrt(EbN0) * (1 + r / N)) + erfc(sqrt(EbN0) * (1 - r / N)));
    end
    Pe = Pe / numel(R);
end

function Pe = pe_approx(R, N, EbN0)
% Approximate BER: only the worst-case term, with its multiplicity M
% (number of (shift, U2 bit) combinations that reduce the useful amplitude to N - p)
    p = max(abs(R));
    M = sum(abs(R) == p) * (1 + (p == 0));
    Pe = M / (2 * numel(R)) * 0.5 * erfc(sqrt(EbN0) * (1 - p / N));
end

function plot_case(fig_num, x_an, y_pam, y_ex, y_ap, x_sim, y_sim, ttl)
% One figure per value of p: 2-PAM, analytic, simulated and approximated curves
    figure(fig_num); set(gcf, 'Name', sprintf('Figure %d', fig_num));
    semilogy(x_an, y_pam, 'r--', 'LineWidth', 1.8); hold on;
    semilogy(x_an, y_ex, 'b-', 'LineWidth', 1.3);
    semilogy(x_sim, y_sim, 'ko', 'MarkerSize', 7, 'LineWidth', 1.2);
    semilogy(x_an, y_ap, 'm:', 'LineWidth', 2);
    grid on; xlim([0 20]); ylim([1e-8 1]); xticks(0:2:20);
    xlabel('E_b/N_0 [dB]'); ylabel('BER');
    legend('2-PAM', 'Analytic', 'Simulation', 'Approximated', 'Location', 'southwest');
    title(ttl);
end

function plot_summary(fig_num, x_an, EbN0_an, pam, R_list, N, x_sim, ber_sim, p_vec, ttl)
% Analytic curves and simulated points for all the values of p
    figure(fig_num); set(gcf, 'Name', sprintf('Figure %d', fig_num));
    colors = lines(numel(p_vec));
    semilogy(x_an, pam(EbN0_an), 'k--', 'LineWidth', 1.5); hold on;
    leg = {'2-PAM'};
    for k = 1:numel(p_vec)
        semilogy(x_an, pe_exact(R_list{k}, N, EbN0_an), '-', 'Color', colors(k, :), 'LineWidth', 1.5);
        leg{end + 1} = sprintf('Analytic, p = %d', p_vec(k)); %#ok<AGROW>
    end
    for k = 1:numel(p_vec)
        semilogy(x_sim, ber_sim(k, :), 'o', 'Color', colors(k, :), 'MarkerSize', 6, 'LineWidth', 1.2);
        leg{end + 1} = sprintf('Simulation, p = %d', p_vec(k)); %#ok<AGROW>
    end
    grid on; xlim([0 20]); ylim([1e-8 1]); xticks(0:2:20);
    xlabel('E_b/N_0 [dB]'); ylabel('BER');
    legend(leg, 'Location', 'southwest', 'NumColumns', 2);
    title(ttl);
end