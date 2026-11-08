% ==========================================
% Photon Interaction Dominance Plot
% ==========================================
% Approximate per-atom cross sections (barn/atom) for the three main photon
% interactions, so that their relative size and the dominance regions can be
% compared for any element:
%   - photoelectric: semi-empirical sigma = C * Z^4.5 / E^3, with C fitted to
%     NIST XCOM silicon data (10-100 keV); the Z^4.5 / E^-3 scaling reproduces
%     the classic dominance boundaries (Si ~50 keV, Pb ~0.5 MeV; Evans)
%   - Compton: Z times the Klein-Nishina cross section per electron
%   - pair production (nucleus + electron fields): Bethe-Heitler, threshold
%     form near 1.022 MeV blended into the no-screening form, capped at complete screening
% For measured values see photon_interaction_xcom_silicon.m (NIST XCOM).
% Revised October 2026: physical (not normalised) cross sections; Z = 14 (silicon).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019a or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary.

clear; clc; close all;

%% Choose target material atomic number
Z = 14;   % Silicon
% Try Z=82 for Lead to see strong Z dependence

%% Photon energy range (MeV)
E = logspace(-2,2,500);   % 0.01 MeV to 100 MeV

%% Constants
me    = 0.51099895;       % electron rest mass energy (MeV)
r0    = 2.8179403e-13;    % classical electron radius (cm)
alpha = 1/137.035999;     % fine-structure constant
barn  = 1e-24;            % cm^2

%% --- 1. Photoelectric Effect (semi-empirical, fitted to NIST XCOM silicon)
C_pe = 9.626e-9;          % barn MeV^3
sigma_pe = C_pe * Z^4.5 ./ E.^3;                       % barn/atom

%% --- 2. Compton Scattering (Klein–Nishina total cross section)
epsilon = E / me;

sigma_kn = 2*pi*r0^2 * ...
    ((1+epsilon)./epsilon.^2 .* ...
    ( (2*(1+epsilon)./(1+2*epsilon)) - log(1+2*epsilon)./epsilon ) + ...
    log(1+2*epsilon)./(2*epsilon) - ...
    (1+3*epsilon)./(1+2*epsilon).^2);                  % cm^2 per electron

sigma_compton = Z * sigma_kn / barn;                    % barn/atom

%% --- 3. Pair Production (only above threshold, Bethe–Heitler)
k = E / me;                                             % photon energy in m_e c^2
pre = alpha * r0^2 / barn * Z*(Z+1);                    % barn (nucleus + electron fields)
f_threshold = (2*pi/3) * ((k-2)./k).^3;                 % near threshold
f_noscreen  = (28/9)*log(2*k) - 218/27;                 % 1 << k << 1/(alpha Z^(1/3))
f_screen    = (28/9)*log(183*Z^(-1/3)) - 2/27;          % complete screening limit
sigma_pair = zeros(size(E));
idx = k > 2;
% smooth transition from the threshold form to the no-screening form (soft maximum)
f_pair = (f_threshold(idx).^4 + max(f_noscreen(idx), 0).^4).^(1/4);
sigma_pair(idx) = pre * min(f_pair, f_screen);

%% Dominance boundaries
[~, i1] = min(abs(log(sigma_pe ./ sigma_compton)));
above = find(sigma_pair > sigma_compton, 1);
fprintf('Z = %d: photoelectric = Compton at %.3g MeV', Z, E(i1));
if ~isempty(above), fprintf('; Compton = pair at %.3g MeV', E(above)); end
fprintf('\n');

%% Plot
figure;
loglog(E, sigma_pe, 'k-', 'LineWidth', 2); hold on;
loglog(E, sigma_compton, 'b-', 'LineWidth', 2);
loglog(E, sigma_pair, 'r-', 'LineWidth', 2);
if ~isempty(which('theme')), theme(gcf, 'light'); end   % black curve visible in dark theme

grid on
xlabel('Photon Energy (MeV)')
ylabel('Cross Section (barn/atom)')
title(['Photon Interaction Dominance (Z = ', num2str(Z), ')'])
ylim([1e-3 1e5])

legend('Photoelectric','Compton','Pair Production','Location','southwest')
set(gca,'FontSize',12)
