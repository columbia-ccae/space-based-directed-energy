% ==========================================
% Photon Interaction Cross Sections of Silicon
% Using NIST XCOM Data
% ==========================================
% Data: NIST XCOM Photon Cross Sections Database (M. J. Berger et al., NIST
% Standard Reference Database 8), silicon. Columns 2-6 of the file are partial
% cross sections in barn/atom; columns 7-8 are totals in cm^2/g.
% The partial cross sections are converted to cm^2/g (revised October 2026).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019a or later, no toolboxes. Tested with R2026b.
% Inputs: xcom_silicon.txt (NIST XCOM output, in ../Data/NIST-XCOM).
% Outputs: 2 figures and a console line (summed partials vs the XCOM total).

clear; clc; close all;

%% Load XCOM data file
% XCOM output for silicon (in ../Data/NIST-XCOM); use another XCOM export for other materials
filename = fullfile(fileparts(mfilename('fullpath')), '..', 'Data', 'NIST-XCOM', 'xcom_silicon.txt');

% Import numeric columns only
data = readmatrix(filename);

% XCOM standard column format:
% Col 1: Energy (MeV)
% Col 2: Coherent scattering                 (barn/atom)
% Col 3: Incoherent (Compton)                (barn/atom)
% Col 4: Photoelectric                       (barn/atom)
% Col 5: Pair production (nuclear field)     (barn/atom)
% Col 6: Pair production (electron field)    (barn/atom)
% Col 7: Total attenuation with coherent     (cm^2/g)
% Col 8: Total attenuation without coherent  (cm^2/g)

NA   = 6.02214076e23;          % Avogadro constant (1/mol)
A_Si = 28.0855;                % molar mass of silicon (g/mol)
b2cm2g = NA / A_Si * 1e-24;    % barn/atom -> cm^2/g

E = data(:,1);
mu_compton = data(:,3) * b2cm2g;
mu_photo = data(:,4) * b2cm2g;
mu_pair = (data(:,5) + data(:,6)) * b2cm2g;

% Consistency check: converted partials must add up to the XCOM total (col 7)
mu_total = sum(data(:,2:6), 2) * b2cm2g;
fprintf('Max deviation from the XCOM total (col 7): %.2g %%\n', ...
    100*max(abs(mu_total - data(:,7)) ./ data(:,7), [], 'omitnan'));

%% Plot
figure;
if ~isempty(which('theme')), theme(gcf, 'light'); end   % black curve visible in dark theme
loglog(E, mu_photo, 'k-', 'LineWidth', 2); hold on;
loglog(E, mu_compton, 'b-', 'LineWidth', 2);
loglog(E, mu_pair, 'r-', 'LineWidth', 2);

grid on
xlabel('Photon Energy (MeV)')
ylabel('Mass Attenuation Coefficient \mu/\rho (cm^2/g)')
title('Photon Interaction Processes (NIST XCOM Data)')
legend('Photoelectric','Compton','Pair Production','Location','southwest')
set(gca,'FontSize',12)

%% Determine dominance regions
[~, idx_max] = max([mu_photo mu_compton mu_pair], [], 2);

figure;
if ~isempty(which('theme')), theme(gcf, 'light'); end   % black curve visible in dark theme
loglog(E, mu_photo, 'k-', 'LineWidth', 1.5); hold on;
loglog(E, mu_compton, 'b-', 'LineWidth', 1.5);
loglog(E, mu_pair, 'r-', 'LineWidth', 1.5);

for i = 1:length(E)
    if idx_max(i) == 1
        plot(E(i), mu_photo(i), 'ko', 'MarkerSize', 3)
    elseif idx_max(i) == 2
        plot(E(i), mu_compton(i), 'bo', 'MarkerSize', 3)
    else
        plot(E(i), mu_pair(i), 'ro', 'MarkerSize', 3)
    end
end

grid on
xlabel('Photon Energy (MeV)')
ylabel('\mu/\rho (cm^2/g)')
title('Dominant Photon Interaction Mechanism')
legend('Photoelectric','Compton','Pair Production')