% plot_niel_profiles.m
% NIEL of protons (a) and electrons (b) in SiC, GaAs, GaN, Si, InAs and InP vs energy, from
% the SR-NIEL sheet of the Chapter 12 NIEL/SCREAM workbook (values from the SR-NIEL
% calculator, www.sr-niel.org; M. J. Boschini, P. G. Rancoita, M. Tacconi): the book's
% Chapter 12, Figure 8. The workbook's own proton chart plots five of the six materials
% against the row number instead of the energy; this script uses the energies.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later, no toolboxes. Tested with R2026b.
% Inputs: Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx (sheet SR-NIEL).
% Outputs: 1 figure, saved as niel_profiles.png (600 dpi) and niel_profiles.pdf in this folder.

here = fileparts(mfilename('fullpath'));
wb = fullfile(here, '..', 'Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx');
C = readcell(wb, 'Sheet', 'SR-NIEL', 'Range', 'A1:H171');

% one block of 23 energies per material; the block title (e.g. 'GaAs (Ed = 10 eV)') is 4 rows above
names = {'SiC', 'GaAs', 'GaN', 'Si', 'InAs', 'InP'};
first = [9 37 65 93 121 149];                       % first data row of each block
styles = {'-', ':', '--', '--', '-', '-.'};
colors = [0.12 0.33 0.48; 0.93 0.49 0.19; 0.08 0.36 0.16; 0.20 0.65 0.86; 0.60 0.17 0.55; 0.38 0.65 0.20];

f = figure('Units', 'inches', 'Position', [1 1 6.46 2.49], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
t = tiledlayout(f, 1, 2, 'TileSpacing', 'loose', 'Padding', 'compact');
spec = struct('title', {'Proton SR-NIEL', 'Electron SR-NIEL'}, 'xcol', {1, 6}, 'ycol', {3, 8}, ...
    'xlabel', {'Proton Energy (MeV)', 'Electron Energy (MeV)'}, 'xlim', {[0.1 1000], [0.1 10]}, ...
    'xtick', {10.^(-1:3), 10.^(-1:1)}, 'ylim', {[1e-3 1], [1e-5 1e-4]}, ...
    'legend', {'northeast', 'northwest'}, 'panel', {'(a)', '(b)'});
for p = 1:2
    ax = nexttile(t); hold(ax, 'on');
    for k = 1:numel(names)
        r = first(k) + (0:22);
        assert(startsWith(string(C{first(k) - 4, 1}), names{k}), 'Unexpected layout of the SR-NIEL sheet');
        E = cellfun(@tonum, C(r, spec(p).xcol)); S = cellfun(@tonum, C(r, spec(p).ycol));
        S(S <= 0) = NaN;                            % no displacements below the threshold
        plot(ax, E, S, styles{k}, 'Color', colors(k, :), 'LineWidth', 1.3, 'DisplayName', names{k});
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'FontSize', 9, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', ...
        'XMinorGrid', 'off', 'YMinorGrid', 'off', 'XLim', spec(p).xlim, 'YLim', spec(p).ylim, ...
        'XTick', spec(p).xtick);
    xlabel(ax, {spec(p).xlabel, spec(p).panel}, 'FontSize', 10);   % panel label (a)/(b) below
    ylabel(ax, 'NIEL (MeV cm^2 g^{-1})', 'FontSize', 10);
    title(ax, spec(p).title, 'FontSize', 10, 'FontWeight', 'bold');
    legend(ax, 'Location', spec(p).legend, 'FontSize', 9, 'Box', 'off');
end
exportgraphics(f, fullfile(here, 'niel_profiles.png'), 'Resolution', 600);
exportgraphics(f, fullfile(here, 'niel_profiles.pdf'), 'ContentType', 'vector');

function x = tonum(v)
% Numeric value of a spreadsheet cell; NaN for text and empty cells.
if isnumeric(v) && isscalar(v), x = double(v); else, x = NaN; end
end
