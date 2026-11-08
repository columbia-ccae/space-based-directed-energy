%% ---------------------------------------------------------
%  Electrolyte and electrode reactions: one subplot per reaction
%  Arrhenius rate constants vs temperature (250-450 K) of the four thermal-abuse
%  reactions of a LiCoO2/graphite Li-ion cell, each on its own linear axis.
%  Parameters: electrolyte_abuse_kinetics.m (literature values, see there).
%  Revised October 2026: shares the literature parameters with electrolyte_arrhenius_rates.m.
%% ---------------------------------------------------------
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters in electrolyte_abuse_kinetics.m.
% Outputs: 1 figure.

clear; clc; close all;

T = linspace(250, 450, 500);  % K
R = 8.314;                    % J/(mol*K)
[names, A, Ea] = electrolyte_abuse_kinetics();
colors = {'b', 'r', 'm', 'k'};

figure('Position', [200 200 900 700]);
for i = 1:numel(names)
    subplot(2, 2, i);
    plot(T, A(i) .* exp(-Ea(i) ./ (R .* T)), colors{i}, 'LineWidth', 2);
    grid on;
    xlabel('Temperature (K)');
    ylabel(sprintf('k_%d (1/s)', i));
    title(names{i}, 'Units', 'normalized', 'Position', [0.5 1.07 0]);   % clear of the axis exponent
    set(gca, 'FontSize', 12);
end
