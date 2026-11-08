% electrolyte_arrhenius_rates.m
% Arrhenius rate constants vs temperature (250-450 K) of the four thermal-abuse
% reactions of a LiCoO2/graphite Li-ion cell (SEI decomposition, anode-electrolyte,
% cathode-electrolyte and electrolyte decomposition), on a logarithmic axis.
% Parameters: electrolyte_abuse_kinetics.m (literature values, see there).
% Revised October 2026: literature parameters and a logarithmic axis.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters in electrolyte_abuse_kinetics.m.
% Outputs: 1 figure and a console table.
clear; clc; close all;

T = linspace(250, 450, 401);  % K
R = 8.314;                    % J/(mol*K)
[names, A, Ea] = electrolyte_abuse_kinetics();

k = A(:) .* exp(-Ea(:) ./ (R .* T));   % rate constants [1/s], one row per reaction

figure;
semilogy(T, k, 'LineWidth', 2);
xlabel('Temperature (K)');
ylabel('Rate constant k (1/s)');
title('Arrhenius Rate Constants of Li-Ion Thermal-Abuse Reactions (LiCoO_2/graphite)');
legend(names, 'Location', 'northwest');
ylim([1e-20 1e5]);
grid on;

T_show = [300 350 400 450];
fprintf('Rate constants k (1/s):\n%-27s', 'Reaction');
fprintf('%11.0f K', T_show); fprintf('\n');
for i = 1:numel(names)
    fprintf('%-27s', names{i});
    fprintf('%13.2e', A(i) .* exp(-Ea(i) ./ (R .* T_show))); fprintf('\n');
end
