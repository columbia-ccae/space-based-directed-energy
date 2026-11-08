% plot_displacement_energy.m
% Displacement threshold energy E_d of semiconductors vs reciprocal lattice constant
% 1/A0, with the empirical fit E_d = 1778.4 (1/A0)^3.01 and GaN at 19 +- 2 eV: the
% picture on the SR-NIEL sheet of the Chapter 12 NIEL/SCREAM workbook. Data of
% Ionascut-Nedelcescu et al., IEEE Trans. Nucl. Sci. 49 (2002), Fig. 6 (see the CSV).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: displacement_energy_ionascut2002.csv (this folder).
% Outputs: 1 figure, saved as displacement_energy.png in this folder.

here = fileparts(mfilename('fullpath'));
T = readtable(fullfile(here, 'displacement_energy_ionascut2002.csv'), 'CommentStyle', '#', 'TextType', 'string');
dirB = T.group == "direct"; indB = T.group == "indirect"; gan = T.group == "this work";

f = figure('Units', 'pixels', 'Position', [100 100 635 497], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f); hold(ax, 'on'); set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 11, 'Box', 'on');
xf = linspace(0.145, 0.29, 100);
hf = plot(ax, xf, 1778.4*xf.^3.01, '-', 'Color', [0.45 0.75 0.15], 'LineWidth', 2);
hd = plot(ax, T.inv_a0_per_angstrom(dirB), T.Ed_eV(dirB), 's', 'MarkerSize', 7, ...
    'MarkerFaceColor', [0.85 0.1 0.1], 'MarkerEdgeColor', [0.6 0 0]);
hi = plot(ax, T.inv_a0_per_angstrom(indB), T.Ed_eV(indB), 'v', 'MarkerSize', 8, ...
    'MarkerFaceColor', [0.15 0.55 0.65], 'MarkerEdgeColor', [0.05 0.35 0.45]);
errorbar(ax, T.inv_a0_per_angstrom(gan), T.Ed_eV(gan), T.Ed_uncertainty_eV(gan), ...
    'Color', [0.1 0.2 0.6], 'LineWidth', 1, 'CapSize', 5);
hg = plot(ax, T.inv_a0_per_angstrom(gan), T.Ed_eV(gan), 'o', 'MarkerSize', 8, ...
    'MarkerFaceColor', 'w', 'MarkerEdgeColor', [0.1 0.2 0.6], 'LineWidth', 1.5);

% labels: {material, text x, text y, alignment, leader line to the point (true/false)}
L = {'InSb',0.1538,5.72,'center',false; 'CdTe',0.1537,7.45,'center',false; ...
     'GaSb',0.1690,6.45,'left',true; 'ZnTe',0.1665,5.80,'left',true; ...
     'InAs',0.1585,7.95,'right',true; 'CdSe',0.1648,9.3,'center',false; 'InP',0.1709,7.22,'center',false; ...
     'CdS',0.1800,7.45,'left',true; 'ZnSe',0.1800,8.45,'left',true; 'GaAs',0.1740,10.45,'right',false; ...
     'ZnS',0.1872,11.0,'left',false; 'Ge',0.1763,15.7,'center',false; 'Si',0.1838,14.0,'center',false; ...
     'SiC',0.2266,23.8,'center',false; 'C',0.2802,33.2,'center',false; 'GaN',0.2297,19.0,'left',false};
for k = 1:size(L, 1)
    text(ax, L{k,2}, L{k,3}, L{k,1}, 'FontSize', 10, 'HorizontalAlignment', L{k,4});
    if L{k,5}
        i = T.material == L{k,1};
        plot(ax, [L{k,2}*(1 + 0.004*sign(T.inv_a0_per_angstrom(i) - L{k,2})) T.inv_a0_per_angstrom(i)], ...
            [L{k,3} T.Ed_eV(i)], 'k-', 'LineWidth', 0.5, 'HandleVisibility', 'off');
    end
end
xlim(ax, [0.14 0.29]); ylim(ax, [5 45]);
xticks(ax, 0.14:0.02:0.28); yticks(ax, [5 6 7 8 9 10 20 30 40]);
xlabel(ax, '1/A_0 (Å^{-1})', 'FontWeight', 'bold'); ylabel(ax, 'E_d (eV)', 'FontWeight', 'bold');
text(ax, 0.146, 36, {'E_d = 1778.4 (1/A_0)^{3.01}', 'R = 0.981'}, 'FontSize', 11);
legend(ax, [hd hg hi hf], {'Direct bandgap', 'GaN (19 \pm 2 eV)', 'Indirect bandgap', 'Fit'}, ...
    'Location', 'southeast', 'FontSize', 10);
title(ax, 'Displacement energy vs reciprocal lattice constant', 'FontWeight', 'normal');
print(f, fullfile(here, 'displacement_energy.png'), '-dpng', '-r192');
