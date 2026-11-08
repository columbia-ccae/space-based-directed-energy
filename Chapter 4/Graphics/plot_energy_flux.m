% plot_energy_flux.m
% Spectral energy flux of a 288 K blackbody (Planck's law) with three marked
% wavelengths: the picture on the Energy Flux sheet of the Chapter 4 PV workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: the temperature and the marked wavelengths below.
% Outputs: 1 figure, saved as energy_flux.png in this folder.

here = fileparts(mfilename('fullpath'));
T = 288;                                     % temperature [K]
pts = [5 10.06 25];                          % marked wavelengths [um]
C1 = 3.742e8; C2 = 1.4387e4;                 % radiation constants [W um^4/m^2], [um K]
planck = @(lam) C1./(lam.^5.*(exp(C2./(lam*T)) - 1));    % W/m^2 per um
lam = linspace(0.5, 50, 2000);

f = figure('Units', 'pixels', 'Position', [100 100 852 394], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f); plot(ax, lam, planck(lam), 'k-', 'LineWidth', 1.5); hold(ax, 'on');
plot(ax, pts, planck(pts), 'o', 'MarkerSize', 9, 'MarkerFaceColor', [0.2 0.6 0.85], 'MarkerEdgeColor', [0.1 0.3 0.5]);
for k = 1:numel(pts)
    text(ax, pts(k) + 0.9, planck(pts(k)) + 1.3, ['(' num2str(pts(k)) ' \mum, ' sprintf('%.2f', planck(pts(k))) ' W/m^2)'], 'FontSize', 11);
end
xlim(ax, [0 50]); ylim(ax, [0 30]); grid(ax, 'on'); ax.XGrid = 'off'; ax.FontSize = 11;
xlabel(ax, 'Wavelength (\mum)', 'FontWeight', 'bold'); ylabel(ax, 'Energy flux (W/m^2 per \mum)', 'FontWeight', 'bold');
title(ax, sprintf('Blackbody emission at %g K (Planck''s law)', T), 'FontWeight', 'normal');
print(f, fullfile(here, 'energy_flux.png'), '-dpng', '-r192');
