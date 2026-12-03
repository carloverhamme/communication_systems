%% Ex.3
%Part 1

clear; clc; close all;
RE = 6371e3;%m
h  = 35786e3; %m
c  = 3e8; %m/s
f0 = 12e9;%Ku-band
theta_sel = 35;

% Q2
d_sel = sqrt((RE + h)^2 - (RE * cosd(theta_sel))^2) - RE * sind(theta_sel);
fprintf('At theta_e = %d deg: d = %.2f km\n', ...
    theta_sel, d_sel / 1e3);

% Q3
theta = linspace(10, 90, 500);
d = sqrt((RE + h)^2 - (RE * cosd(theta)).^2) - RE * sind(theta);
fspl = 20 * log10(4 * pi * d * f0 / c);% Free Space Path Loss

figure;
subplot(2, 1, 1);
plot(theta, d / 1e3, 'LineWidth', 1.4); hold on;
plot(theta_sel, d_sel / 1e3, 'ro', 'MarkerSize', 7, 'MarkerFaceColor', 'r');
grid on; xlim([10 90]);
xlabel('Elevation Angle \theta_e [deg]');
ylabel('Slant Range d [km]');
title('GEO Satellite-to-User Distance vs. Elevation Angle');
legend('d(\theta_e)', 'Selected (\theta_e = 35^\circ)', 'Location', 'NorthEast');

subplot(2, 1, 2);
plot(theta, fspl, 'LineWidth', 1.4);
grid on; xlim([10 90]);
xlabel('Elevation Angle \theta_e [deg]');
ylabel('FSPL [dB]');
title('Free-Space Path Loss vs. Elevation Angle (f_0 = 12 GHz)');
legend('FSPL(\theta_e)', 'Selected (\theta_e = 35^\circ)', 'Location', 'NorthEast');



%% Part 2
k  = 1.38e-23;% Boltzmann constan

lambda  = c / f0;
B = 36e6;
PTX_W = 120;
DTX= 2.4; 
DRX = 0.6;
eta_TX = 0.65;
eta_RX =0.65;
theta_e= 35;
T=120;
L_add= 3;

d = sqrt((RE + h)^2 - (RE * cosd(theta_e))^2) - RE * sind(theta_e);

% Q5
GTX_dBi = 10 * log10(eta_TX * (pi * DTX / lambda)^2);
GRX_dBi = 10 * log10(eta_RX * (pi * DRX / lambda)^2);

% Q6
PTX_dBW  = 10 * log10(PTX_W);
EIRP_dBW = PTX_dBW + GTX_dBi;

% Q7
FSPL_dB = 20 * log10(4 * pi * d / lambda);

% Q8
Ltot_dB = FSPL_dB + L_add;

% Q9
PRX_dBW = EIRP_dBW - Ltot_dB + GRX_dBi;

% Q10
PN_dBW = 10 * log10(k * T * B);

% Q11
SNR_dB = PRX_dBW - PN_dBW;

% Q12
Parameters = {'GTX [dBi]'; 'GRX [dBi]'; 'EIRP [dBW]'; 'FSPL [dB]'; ...
    'L_tot [dB]'; 'PRX [dBW]'; 'PN [dBW]'; 'SNR [dB]'};
Values     = [GTX_dBi; GRX_dBi; EIRP_dBW; FSPL_dB; ...
    Ltot_dB; PRX_dBW; PN_dBW; SNR_dB];
LinkBudget = table(Parameters, round(Values, 2))


%% Part 3


% Q13 and Q14
eta = 5.900855;     % Spectral efficiency [bit/symbol]
Rs = B;             % Symbol rate [symbol/s]
Rb = eta * Rs;      % Bit rate [bit/s]

% Q15
ch_rate = 5e6;
n_channels = floor(Rb / ch_rate);

% Q16
SNR_lin = 10^(SNR_dB / 10);
C = B * log2(1 + SNR_lin);

fprintf('Bit rate Rb = %.2f Mbit/s\n', Rb / 1e6);
fprintf('HD TV channels = %d (exact: %.2f)\n', n_channels, Rb / ch_rate);
fprintf('Shannon capacity C = %.2f Mbit/s\n', C / 1e6);
fprintf('Rb / C = %.1f%% (gap = %.2f dB)\n', 100 * Rb / C, 10 * log10(C / Rb));