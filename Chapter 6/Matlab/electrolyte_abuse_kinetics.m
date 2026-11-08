function [names, A, Ea] = electrolyte_abuse_kinetics()
%ELECTROLYTE_ABUSE_KINETICS Arrhenius parameters of the thermal-abuse reactions of a
% LiCoO2/graphite Li-ion cell, shared by electrolyte_arrhenius_rates.m and
% electrolyte_arrhenius_rates_subplots.m.
%   [names, A, Ea] = electrolyte_abuse_kinetics() returns the reaction names (cell),
%   the frequency factors A [1/s] and the activation energies Ea [J/mol].
% Values as compiled by G.-H. Kim, A. Pesaran, R. Spotnitz, "A three-dimensional
% thermal abuse model for lithium-ion cells", J. Power Sources 170 (2007) 476-489
% (originally from Hatchard et al., 2001, and, for the electrolyte decomposition,
% Spotnitz and Franklin, 2003); the same values are listed in C. F. Lopez,
% J. A. Jeevarajan, P. P. Mukherjee, J. Electrochem. Soc. 162 (2015) A2163, Table II.
% In the full models these rate constants multiply concentration terms; on their
% own they show how strongly each reaction accelerates with temperature.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: the reaction names and Arrhenius parameters.
names = {'SEI decomposition', 'Anode-electrolyte', 'Cathode-electrolyte', 'Electrolyte decomposition'};
A  = [1.667e15, 2.5e13,   6.667e13, 5.14e25];   % 1/s
Ea = [1.3508e5, 1.3508e5, 1.396e5,  2.74e5];    % J/mol
end
