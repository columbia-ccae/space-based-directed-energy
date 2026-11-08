% plot_stopping_power_mott.m
% Nuclear stopping power from the Mott and McKinley-Feshbach scattering cross
% sections (equations as given by the SR-NIEL calculator, www.sr-niel.org; M. J.
% Boschini, P. G. Rancoita, M. Tacconi): picture on the Nuclear Stopping Power sheet
% of the Chapter 12 stopping-power workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as stopping_power_mott.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 728 254], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
ax = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); xlim(ax, [0 1]); ylim(ax, [0 1]);
text(ax, 0.02, 0.78, ['$\displaystyle -\left(\frac{dE}{dx}\right)^{\mathrm{Mott}}_{\mathrm{nucl}} = n_A \int_0^{T_{max}} ' ...
    '\frac{d\sigma^{\mathrm{Mott}}_{sc,F,CoM}(T)}{dT}\,T\,dT \qquad (1)$'], 'Interpreter', 'latex', 'FontSize', 15);
text(ax, 0.02, 0.50, 'or', 'Interpreter', 'latex', 'FontSize', 16);
text(ax, 0.02, 0.22, ['$\displaystyle -\left(\frac{dE}{dx}\right)^{\mathrm{McF}}_{\mathrm{nucl}} = n_A \int_0^{T_{max}} ' ...
    '\frac{d\sigma^{\mathrm{McF}}_{sc,F,CoM}(T)}{dT}\,T\,dT \qquad (2)$'], 'Interpreter', 'latex', 'FontSize', 15);
print(f, fullfile(here, 'stopping_power_mott.png'), '-dpng', '-r192');
