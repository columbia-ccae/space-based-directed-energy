% plot_stopping_power_gaas.m
% Nuclear mass stopping power of a compound (GaAs) from those of its elements, weighted
% by atomic weight (as used by the SR-NIEL calculator, www.sr-niel.org; M. J. Boschini,
% P. G. Rancoita, M. Tacconi): picture on the Nuclear Stopping Power sheet of the
% Chapter 12 stopping-power workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as stopping_power_gaas.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 1958 204], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
ax = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); xlim(ax, [0 1]); ylim(ax, [0 1]);
text(ax, 0.01, 0.68, ['$\displaystyle \left(\frac{dE_{\mathrm{nucl}}}{d\chi}\right)_{\mathrm{GaAs}} = ' ...
    '\frac{A_{\mathrm{Ga}}}{A_{\mathrm{Ga}}+A_{\mathrm{As}}}\left(\frac{dE_{\mathrm{nucl}}}{d\chi}\right)_{\mathrm{Ga}} + ' ...
    '\frac{A_{\mathrm{As}}}{A_{\mathrm{Ga}}+A_{\mathrm{As}}}\left(\frac{dE_{\mathrm{nucl}}}{d\chi}\right)_{\mathrm{As}}$'], ...
    'Interpreter', 'latex', 'FontSize', 27);
text(ax, 0.01, 0.17, ['with $(dE_{\mathrm{nucl}}/d\chi)_{\mathrm{Ga,\,As}}$ the nuclear mass stopping powers ' ...
    '(MeV cm$^2$/g) and $A_{\mathrm{Ga}}$, $A_{\mathrm{As}}$ the atomic weights of gallium and arsenic.'], ...
    'Interpreter', 'latex', 'FontSize', 22);
print(f, fullfile(here, 'stopping_power_gaas.png'), '-dpng', '-r192');
