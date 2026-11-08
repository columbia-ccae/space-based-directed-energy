% plot_climate_parameters.m
% Parameters of the simple 1-D climate model on the Earth-Atm Climate Model sheet of
% the Chapter 4 PV workbook (shortwave: surface albedo, atmospheric transmittance and
% albedo; longwave: atmospheric transmittance and reflectance; conductive transfer):
% the picture on that sheet.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: the parameter values below (the sheet's Earth values).
% Outputs: 1 figure, saved as climate_parameters.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 639 183], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
ax = axes(f, 'Position', [0 0 1 1], 'Visible', 'off'); xlim(ax, [0 1]); ylim(ax, [0 1]);
col = {'\textbf{Inward flux:}', '\textbf{Outward flux:}', '\textbf{Conductive heat transfer:}'};
val = {{'$\alpha_s = 0.11$', '$t_a = 0.53$', '$\alpha_a = 0.3$'}, {'${t''}_a = 0.06$', '${\alpha''}_a = 0.31$'}, ...
       {'$C = 2.5\ \mathrm{W/(m^2\,K)}$'}};
xs = [0.02 0.33 0.60];
for j = 1:3
    text(ax, xs(j), 0.86, col{j}, 'Interpreter', 'latex', 'FontSize', 14);
    for i = 1:numel(val{j})
        text(ax, xs(j) + 0.03, 0.62 - 0.22*(i-1), val{j}{i}, 'Interpreter', 'latex', 'FontSize', 15);
    end
end
print(f, fullfile(here, 'climate_parameters.png'), '-dpng', '-r192');
