% plot_stopping_power_wm.m
% Nuclear stopping power for the screened Rutherford (Wentzel-Moliere) cross section,
% its high-energy approximation and closed form (equations as given by the SR-NIEL
% calculator, www.sr-niel.org; M. J. Boschini, P. G. Rancoita, M. Tacconi): picture on
% the Nuclear Stopping Power sheet of the Chapter 12 stopping-power workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as stopping_power_wm.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 1548 432], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
ax = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); xlim(ax, [0 1]); ylim(ax, [0 1]);
fs = 21; k = '2\pi n_A\,(zZe^2)^2\,\frac{E^2}{p^2 M c^4}';
text(ax, 0.01, 0.88, ['$\displaystyle -\left(\frac{dE}{dx}\right)_{\mathrm{nucl}} \approx ' k ...
    '\left[\ln\!\left(\frac{1}{A_s}\right) - 1\right] \qquad (1)$'], 'Interpreter', 'latex', 'FontSize', fs);
text(ax, 0.01, 0.67, 'Nuclear stopping power (MeV cm$^{-1}$):', 'Interpreter', 'latex', 'FontSize', fs-2);
text(ax, 0.01, 0.46, ['$\displaystyle -\left(\frac{dE}{dx}\right)_{\mathrm{nucl}} = n_A \int_0^{T_{max}} ' ...
    '\frac{d\sigma^{WM}(T)}{dT}\,T\,dT = ' k '\int_0^{T_{max}} \frac{T}{(A_s T_{max} + T)^2}\,dT \qquad (2)$'], ...
    'Interpreter', 'latex', 'FontSize', fs);
text(ax, 0.01, 0.17, ['$\displaystyle \phantom{-\left(\frac{dE}{dx}\right)_{\mathrm{nucl}}} = ' k ...
    '\left[\frac{A_s}{A_s+1} - 1 + \ln\!\left(\frac{A_s+1}{A_s}\right)\right] \qquad (3)$'], ...
    'Interpreter', 'latex', 'FontSize', fs);
print(f, fullfile(here, 'stopping_power_wm.png'), '-dpng', '-r192');
