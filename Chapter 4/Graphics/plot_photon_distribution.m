% plot_photon_distribution.m
% Distribution of photon frequency vs photon energy, the Weibull distribution of the
% Electrical Properties sheet of the Chapter 4 PV workbook (shape 3, scale 3, energy in
% units of 1e-19 J): the picture on that sheet.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: the Weibull parameters below (cells C17-C18 of the sheet).
% Outputs: 1 figure, saved as photon_distribution.png in this folder.

here = fileparts(mfilename('fullpath'));
k = 3; c = 3;                                % Weibull shape and scale
E = linspace(1, 6, 500);                     % photon energy [1e-19 J]
p = (k/c)*(E/c).^(k-1).*exp(-(E/c).^k);

f = figure('Units', 'pixels', 'Position', [100 100 580 405], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f); plot(ax, E, p, '-', 'LineWidth', 1.8, 'Color', [0.2 0.5 0.8]);
xlim(ax, [1 6]); ylim(ax, [0 0.45]); grid(ax, 'on'); ax.XGrid = 'off'; ax.FontSize = 11;
xlabel(ax, 'Photon energy E (10^{-19} J)', 'FontWeight', 'bold'); ylabel(ax, 'f(E)', 'FontWeight', 'bold');
title(ax, {'Distribution of photon frequency', sprintf('Weibull distribution, shape %g, scale %g', k, c)}, 'FontWeight', 'normal');
print(f, fullfile(here, 'photon_distribution.png'), '-dpng', '-r192');
