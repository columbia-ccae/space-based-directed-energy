% plot_integral_fluence.m
% One-year integral fluence of trapped protons and electrons vs energy for circular orbits in the
% inner (1,000-12,000 km) and outer (12,000-36,000 km) Van Allen belts, from the Summary IntFlux
% sheet of the Chapter 12 NIEL/SCREAM workbook (our SPENVIS runs, AE9/AP9 at 55 deg): the four
% charts on that sheet (the book's Chapter 11 Figures 16-19). The workbook's charts label the
% axis "Spectral Fluence (MeV-1 cm-2)"; the values are integral fluences above each energy (cm^-2).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapters 11 and 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx (sheet Summary IntFlux).
% Outputs: 4 figures, saved as integral_fluence_{protons,electrons}_{inner,outer}.png in this folder.

here = fileparts(mfilename('fullpath'));
wb = fullfile(here, '..', 'Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx');
C = readcell(wb, 'Sheet', 'Summary IntFlux', 'Range', 'A1:G1100');

% each altitude block: a label 'N km' in column A, then a header row 'Energy (MeV)', then the data:
% protons in columns A (energy) and B (1-year fluence), 25 rows; electrons in E and F, 23 rows
first = containers.Map('KeyType', 'double', 'ValueType', 'double');
for r = 1:size(C, 1)
    v = C{r, 1};
    if (ischar(v) || isstring(v)) && ~isempty(regexp(char(v), '^\d+ km$', 'once'))
        h = r + find(strcmp(cellfun(@txt, C(r+1:r+5, 1), 'UniformOutput', false), 'Energy (MeV)'), 1);
        first(sscanf(char(v), '%d')) = h + 1;
    end
end

inner = [1000 2000 4000 6000 8000 10000 12000];
outer = 12000:2000:36000;
spec = struct('particle', {'Proton', 'Electron', 'Proton', 'Electron'}, ...
    'belt', {'Inner', 'Inner', 'Outer', 'Outer'}, 'alts', {inner, inner, outer, outer}, ...
    'cols', {[1 2], [5 6], [1 2], [5 6]}, 'n', {25, 23, 25, 23}, ...
    'xlim', {[0.1 1e4], [0.01 10], [0.1 1e4], [0.01 10]}, 'ylim', {[1 1e16], [1 1e16], [1 1e16], [1e9 1e16]}, ...
    'file', {'protons_inner', 'electrons_inner', 'protons_outer', 'electrons_outer'});
markers = {'o', 's', '^', 'd', 'v', 'x', '+', '*', 'p', 'h', '<', '>', 'o'};
for k = 1:numel(spec)
    s = spec(k);
    [f, ax] = newfig([100 100 680 398]);                % printed 16.4 x 10.5 cm
    cols = lines(numel(s.alts));
    for j = 1:numel(s.alts)
        rows = first(s.alts(j)) + (0:s.n - 1);
        E = cellfun(@num, C(rows, s.cols(1))); F = cellfun(@num, C(rows, s.cols(2)));
        F(F <= 0) = NaN;                                % no particles above this energy
        plot(ax, E, F, markers{j}, 'Color', cols(j, :), 'MarkerFaceColor', face(markers{j}, cols(j, :)), ...
            'MarkerSize', 5, 'LineStyle', 'none', 'DisplayName', sprintf('%d km', s.alts(j)));
    end
    set(ax, 'XScale', 'log', 'YScale', 'log', 'XLim', s.xlim, 'YLim', s.ylim, 'FontSize', 9, 'Box', 'on', ...
        'XGrid', 'on', 'YGrid', 'on', 'XMinorGrid', 'off', 'YMinorGrid', 'off');
    xlabel(ax, sprintf('%s Energy (MeV)', s.particle), 'FontSize', 10);
    ylabel(ax, 'Integral Fluence (cm^{-2})', 'FontSize', 10);
    title(ax, {sprintf('%s Integral Fluence, 1 Year', s.particle), sprintf('%s Van Allen Belt', s.belt)}, ...
        'FontSize', 10, 'FontWeight', 'bold');
    legend(ax, 'Location', 'eastoutside', 'FontSize', 9, 'Box', 'off');
    print(f, fullfile(here, ['integral_fluence_' s.file '.png']), '-dpng', '-r192');
end

function [f, ax] = newfig(pos)
% White figure (light theme in R2025a and later) with held axes.
f = figure('Units', 'pixels', 'Position', pos, 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end
ax = axes(f); hold(ax, 'on');
end

function t = txt(v)
% Text of a spreadsheet cell; '' for numbers and empty cells.
if ischar(v) || isstring(v), t = char(v); else, t = ''; end
end

function x = num(v)
% Numeric value of a spreadsheet cell; NaN for text and empty cells.
if isnumeric(v) && isscalar(v), x = double(v); else, x = NaN; end
end

function c = face(m, col)
% Filled markers except for the line-only ones.
if any(strcmp(m, {'x', '+', '*'})), c = 'none'; else, c = col; end
end
