% plot_climate_balances.m
% Energy balances of the surface and the atmosphere in the simple 1-D climate model of
% the Earth-Atm Climate Model sheet of the Chapter 4 PV workbook; with the sheet's Earth
% values they give its surface and atmosphere temperatures (289.3 K, 248.3 K): the
% picture on that sheet.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as climate_balances.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 960 124], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
ax = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); xlim(ax, [0 1]); ylim(ax, [0 1]);
e1 = ['$\displaystyle \textrm{Surface:}\quad t_a(1-\alpha_s)\frac{S_0}{4} + \sigma T_a^4 + {\alpha''}_a\,\sigma T_s^4 ' ...
      '= \sigma T_s^4 + C\,(T_s - T_a) \qquad (1)$'];
e2 = ['$\displaystyle \textrm{Atmosphere:}\quad (1-\alpha_a-t_a+\alpha_s t_a)\frac{S_0}{4} + (1-{t''}_a-{\alpha''}_a)\,\sigma T_s^4 ' ...
      '+ C\,(T_s - T_a) = 2\sigma T_a^4 \qquad (2)$'];
text(ax, 0.01, 0.75, e1, 'Interpreter', 'latex', 'FontSize', 13);
text(ax, 0.01, 0.25, e2, 'Interpreter', 'latex', 'FontSize', 13);
print(f, fullfile(here, 'climate_balances.png'), '-dpng', '-r192');
