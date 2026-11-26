%% Ex.1 Part 1

clear; clc; close all;
m = 7;
N = 2^m - 1;
indices = [0, -1, -2];
tau = 0:N-1;

figure('Name', 'Exercise 1 - Part 1: Cyclic Autocorrelation', 'Position', [100, 100, 900, 700]);

titles = { ...
    'Gold Sequence (i = 0: c_1 \oplus T^0(c_2))', ...
    'Base m-sequence c_2 (i = -1)', ...
    'Base m-sequence c_1 (i = -2)' ...
};
for idx = 1:length(indices)
    goldseq = comm.GoldSequence( ...
        'FirstPolynomial', 'x^7 + x^4 + 1', ...
        'SecondPolynomial', 'x^7 + x + 1', ...
        'FirstInitialConditions', [0 0 0 0 0 0 1], ...
        'SecondInitialConditions', [0 0 0 0 0 0 1], ...
        'Index', indices(idx), ...
        'SamplesPerFrame', N);

    x = goldseq()';
    x_bipolar = 1 - 2 * x;

    % Compute cyclic autocorrelation r_c(tau)
    r_auto = zeros(1, N);
    for t_shift = 0:N-1
        r_auto(t_shift + 1) = sum(x_bipolar .* circshift(x_bipolar, -t_shift));% circshift by -t_shift implements x(n + tau) modulo N
    end

    % Plot results
    subplot(3, 1, idx);
    plot(tau, r_auto, 'LineWidth', 1.2);
    grid on;
    xlim([0 N-1]);
    ylim([-25 135]);
    xlabel('\tau');
    ylabel('r_{c}(\tau)');
    title(titles{idx});
end


%% Part 2

% Q5 the 2 different indices
idx1 = 5;
idx2 = 42;

gold1 = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
    'SecondPolynomial', 'x^7 + x + 1', ...
    'FirstInitialConditions', [0 0 0 0 0 0 1], ...
    'SecondInitialConditions', [0 0 0 0 0 0 1], ...
    'Index', idx1, 'SamplesPerFrame', N);

gold2 = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
    'SecondPolynomial', 'x^7 + x + 1', ...
    'FirstInitialConditions', [0 0 0 0 0 0 1], ...
    'SecondInitialConditions', [0 0 0 0 0 0 1], ...
    'Index', idx2, 'SamplesPerFrame', N);

g1_b = 1 - 2 * gold1()';
g2_b = 1 - 2 * gold2()';

% Q6
r_gold = arrayfun(@(t) sum(g1_b .* circshift(g2_b, -t)), tau);

figure;
subplot(2, 1, 1);
plot(tau, r_gold, 'LineWidth', 1.2);
grid on; xlim([0 N-1]); ylim([-50 50]);
xlabel('\tau'); ylabel('r_{c_1 c_2}(\tau)');
title('Cyclic Cross-Correlation of Two Gold Sequences (N = 127)');

% Q7
% Using x^7 + x^4 + 1 and x^7 + x^3 + 1 (not a preferred pair with x^7 + x^4 + 1)
mseq_nonpref = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
    'SecondPolynomial', 'x^7 + x^3 + 1', ...
    'FirstInitialConditions', [0 0 0 0 0 0 1], ...
    'SecondInitialConditions', [0 0 0 0 0 0 1], ...
    'Index', -1, 'SamplesPerFrame', N);
m2_b = 1 - 2 * mseq_nonpref()';

gold_base1 = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
    'SecondPolynomial', 'x^7 + x + 1', ...
    'FirstInitialConditions', [0 0 0 0 0 0 1], ...
    'SecondInitialConditions', [0 0 0 0 0 0 1], ...
    'Index', -2, 'SamplesPerFrame', N);
m1_b = 1 - 2 * gold_base1()';

% Q8
r_nonpref = arrayfun(@(t) sum(m1_b .* circshift(m2_b, -t)), tau);

subplot(2, 1, 2);
plot(tau, r_nonpref, 'LineWidth', 1.2);
grid on; xlim([0 N-1]); ylim([-50 50]);
xlabel('\tau'); ylabel('r_{m_1 m_2}(\tau)');
title('Cyclic Cross-Correlation of Two Non-Preferred m-Sequences (N = 127)');


%% Part 3
K_vec = 1:200;

% Q10
welch_orig = zeros(size(K_vec));
welch_s1   = zeros(size(K_vec));
welch_sqrt = ceil(sqrt(N)) * ones(size(K_vec));
sidelnikov = zeros(size(K_vec));

for idx = 1:length(K_vec)
    K = K_vec(idx);

    % Welch original (max over s = 1..10)
    w_vals = zeros(1, 10);
    for s = 1:10
        denom = nchoosek(N + s - 1, s);
        arg = (1 / (K * N - 1)) * (K * N / denom - 1);
        if arg > 0
            w_vals(s) = N * (arg)^(1 / (2 * s));
        end
    end
    welch_orig(idx) = ceil(max(w_vals));

    % Welch simplified (s = 1)
    if K > 1
        welch_s1(idx) = ceil(N * sqrt((K - 1) / (K * N - 1)));
    else
        welch_s1(idx) = 0;
    end

    % Sidelnikov binary bound (max over integer s in [0, 2N/5) and s <= 10)
    s_max = min(10, ceil(2 * N / 5) - 1);
    s_vals = zeros(1, s_max + 1);
    for s = 0:s_max
        term1 = (2 * s + 1) * (N - s);
        term2 = s * (s + 1) / 2;
        term3 = (2^s * N^(2 * s + 1)) / (K * factorial(2 * s) * nchoosek(N, s));
        arg = term1 + term2 - term3;
        if arg > 0
            s_vals(s + 1) = sqrt(arg);
        end
    end
    sidelnikov(idx) = ceil(max(s_vals));
end

% Q11
K_gold = 2^m + 1;
G = zeros(K_gold, N);
indices = [-2, -1, 0:(N - 1)];

for k = 1:K_gold
    goldseq = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
        'SecondPolynomial', 'x^7 + x + 1', ...
        'FirstInitialConditions', [0 0 0 0 0 0 1], ...
        'SecondInitialConditions', [0 0 0 0 0 0 1], ...
        'Index', indices(k), 'SamplesPerFrame', N);
    G(k, :) = 1 - 2 * goldseq()';
end

% Compute maximal out-of-phase autocorrelation r_A and maximal cross-correlation r_C
r_A = 0;
r_C = 0;
for i = 1:K_gold
    for tau = 1:(N - 1)
        r_A = max(r_A, abs(sum(G(i, :) .* circshift(G(i, :), -tau))));
    end
    for j = (i + 1):K_gold
        for tau = 0:(N - 1)
            r_C = max(r_C, abs(sum(G(i, :) .* circshift(G(j, :), -tau))));
        end
    end
end
r_M = max(r_A, r_C); % r_M = 17
display("Part 3: r_M = " + r_M)

% Q12 plotting
figure;
plot(K_vec, sidelnikov, 'r-', 'LineWidth', 1.4); hold on;
plot(K_vec, welch_orig, 'bo-', 'LineWidth', 1.1, 'MarkerSize', 4);
plot(K_vec, welch_s1, 'c-', 'LineWidth', 1.4);
plot(K_vec, welch_sqrt, 'k-', 'LineWidth', 1.1);
plot(K_gold, r_M, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
grid on; xlim([0 200]); ylim([0 20]);
xlabel('K'); ylabel('bound');
title('Bounds and Gold Code r_M for N = 127');
legend('Sidelnikov binary', 'Welch original', 'Welch formula', 'Welch sqrt(N)', 'Gold set r_M (K=129)', 'Location', 'SouthEast');


%% Part 4

N_orig = 2^m - 1;
N = 126; % Truncated sequence

% Q14
G_trunc = zeros(K_gold, N);
indices = [-2, -1, 0:(N_orig - 1)];

for k = 1:K_gold
    goldseq = comm.GoldSequence('FirstPolynomial', 'x^7 + x^4 + 1', ...
        'SecondPolynomial', 'x^7 + x + 1', ...
        'FirstInitialConditions', [0 0 0 0 0 0 1], ...
        'SecondInitialConditions', [0 0 0 0 0 0 1], ...
        'Index', indices(k), 'SamplesPerFrame', N_orig);
    seq = 1 - 2 * goldseq()';
    G_trunc(k, :) = seq(1:N); % Drop the 127th chip
end

r_A = 0;
r_C = 0;
for i = 1:K_gold
    for tau = 1:(N - 1)
        r_A = max(r_A, abs(sum(G_trunc(i, :) .* circshift(G_trunc(i, :), -tau))));
    end
    for j = (i + 1):K_gold
        for tau = 0:(N - 1)
            r_C = max(r_C, abs(sum(G_trunc(i, :) .* circshift(G_trunc(j, :), -tau))));
        end
    end
end
r_M = max(r_A, r_C);
display("Part 4: new r_M value: " + r_M);

% Q15 new bounds
welch_orig = zeros(size(K_vec));
welch_s1   = zeros(size(K_vec));
welch_sqrt = ceil(sqrt(N)) * ones(size(K_vec));
sidelnikov = zeros(size(K_vec));

for idx = 1:length(K_vec)
    K = K_vec(idx);

    % Welch original (max over s = 1..10)
    w_vals = zeros(1, 10);
    for s = 1:10
        denom = nchoosek(N + s - 1, s);
        arg = (1 / (K * N - 1)) * (K * N / denom - 1);
        if arg > 0
            w_vals(s) = N * (arg)^(1 / (2 * s));
        end
    end
    welch_orig(idx) = ceil(max(w_vals));

    % Welch simplified (s = 1)
    if K > 1
        welch_s1(idx) = ceil(N * sqrt((K - 1) / (K * N - 1)));
    else
        welch_s1(idx) = 0;
    end

    % Sidelnikov binary bound
    s_max = min(10, ceil(2 * N / 5) - 1);
    s_vals = zeros(1, s_max + 1);
    for s = 0:s_max
        term1 = (2 * s + 1) * (N - s);
        term2 = s * (s + 1) / 2;
        term3 = (2^s * N^(2 * s + 1)) / (K * factorial(2 * s) * nchoosek(N, s));
        arg = term1 + term2 - term3;
        if arg > 0
            s_vals(s + 1) = sqrt(arg);
        end
    end
    sidelnikov(idx) = ceil(max(s_vals));
end

% Q16 plotting
figure;
plot(K_vec, sidelnikov, 'r-', 'LineWidth', 1.4); hold on;
plot(K_vec, welch_orig, 'bo-', 'LineWidth', 1.1, 'MarkerSize', 4);
plot(K_vec, welch_s1, 'c-', 'LineWidth', 1.4);
plot(K_vec, welch_sqrt, 'k-', 'LineWidth', 1.1);
plot(K_gold, r_M, 'kp', 'MarkerSize', 12, 'MarkerFaceColor', 'g');
grid on; xlim([0 200]); ylim([0 52]);
xlabel('K'); ylabel('bound');
title('Bounds and Truncated Gold Code r_M for N = 126');
legend('Sidelnikov binary', 'Welch original', 'Welch formula', 'Welch sqrt(N)', 'Truncated Gold r_M (K=129)', 'Location', 'NorthWest');


%% Part 5
clear; clc; close all;

N = 128;
K = 128;

% Q18+Q19
H = hadamard(N);

G_zero = H * H'; % should be 128 *I_128
off_diag_max = max(max(abs(G_zero - N * eye(N))));
fprintf('Max off-diagonal inner product at tau = 0: %d\n', off_diag_max); % 0

% Q20
r_A = 0;
r_C = 0;
for i = 1:K
    for tau = 1:(N - 1)
        r_A = max(r_A, abs(sum(H(i, :) .* circshift(H(i, :), -tau))));
    end
    for j = (i + 1):K
        for tau = 0:(N - 1)
            r_C = max(r_C, abs(sum(H(i, :) .* circshift(H(j, :), -tau))));
        end
    end
end
r_M = max(r_A, r_C);
fprintf('r_A = %d, r_C = %d, r_M = %d\n', r_A, r_C, r_M);

% Q21 Bounds: See earlier already