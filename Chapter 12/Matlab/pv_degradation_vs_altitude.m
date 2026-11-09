% pv_degradation_vs_altitude.m
% Remaining maximum power (Pmax) of an Emcore ATJ (InGaP/GaAs/Ge) solar cell vs the altitude of
% a circular orbit (1,000 to 36,000 km, 55 deg) for 1- and 15-year missions behind 2 to 5 mil of
% CMG coverglass: the book's Figures 11-14.
%  - Spectra: trapped protons and electrons from the AE9/AP9 runs on the altitude sheets of the
%    Chapter 12 workbook (mission fluence, 95th percentile).
%  - Doses and degradation: ddd-scream (Chapter 11), the displacement damage dose method of NRL
%    (S. R. Messenger et al., 2010), with projected proton ranges as in NRL's SCREAM, the GaAs
%    NIEL, the back of the cell fully shielded, and the Emcore ATJ Pmax curve of R. J. Walters
%    et al., NASA/CP-2007-214494 (2007).
% These results replace the workbook's NEW SCREAM table (see the README).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx (sheets '1000 km'
%   to '36000 km'); ddd-scream in Chapter 11/Matlab/ddd-scream.
% Outputs: 4 figures (Pmax remaining for protons, for electrons and for both; NIEL dose) and a
%   table of key values in the Command Window.

clear; clc; close all;

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'Chapter 11', 'Matlab', 'ddd-scream'));
wb = fullfile(here, '..', 'Textbook Working File Space Radiation NIEL and SCREAM Tool v1.xlsx');

alts = 1000:1000:36000;     % altitudes of the workbook's sheets [km]
mil = 2:5;                  % CMG coverglass thickness [mil]; 1 mil = 25.4 um
years = [1 15];             % mission durations: the 1-year and 15-year blocks of each sheet
first = [10 430];           % first data row of these blocks
opts = {'Cell', 'Emcore ATJ', 'Parameter', 'Pmax', 'Range', 'projected'};

%% Doses and remaining Pmax
na = numel(alts); nt = numel(mil); ny = numel(years);
[Dp, De, rp, re, r] = deal(NaN(na, nt, ny));    % altitude x thickness x duration
for k = 1:na
    C = readcell(wb, 'Sheet', sprintf('%d km', alts(k)), 'Range', 'A1:I460');
    assert(contains(string(C{2, 2}), string(alts(k))) && strcmp(C{6, 1}, '1-year') && ...
        strcmp(C{426, 1}, '15-year'), 'Unexpected layout of sheet %d km', alts(k));
    % [energy (MeV), integral fluence (cm^-2) for each duration]; protons in columns A and C,
    % electrons in G and I
    for y = 1:ny
        rows = first(y) + (0:24);
        p = num(C(rows, [1 3])); e = num(C(rows, [7 9]));
        p = p(~isnan(p(:, 1)), :); e = e(~isnan(e(:, 1)), :);
        if y == 1
            P = p; E = e;
        else
            assert(isequal(P(:, 1), p(:, 1)) && isequal(E(:, 1), e(:, 1)), 'Energies differ, %d km', alts(k));
            P(:, end + 1) = p(:, 2); E(:, end + 1) = e(:, 2); %#ok<SAGROW>
        end
    end
    for j = 1:nt
        R = ddd_scream(P, E, 'Front', {'CMG', 25.4*mil(j)}, opts{:});
        Dp(k, j, :) = R.Dp; De(k, j, :) = R.De; rp(k, j, :) = R.rp; re(k, j, :) = R.re; r(k, j, :) = R.r;
    end
end

%% Key values
avg = @(x) squeeze(mean(x, 2));                 % average over 2-5 mil: altitude x duration
Ap = avg(rp); Ae = avg(re); At = avg(r);
fprintf('Remaining Pmax, average over 2-5 mil CMG: protons / electrons / both\n');
fprintf('%9s   %-22s   %-22s\n', 'Altitude', '1 year', '15 years');
for km = [1000 5000 8000 10000 13000 16000 20000 25000 30000 36000]
    i = alts == km;
    fprintf('%6d km   %.3f / %.3f / %.3f    %.3f / %.3f / %.3f\n', km, Ap(i, 1), Ae(i, 1), At(i, 1), ...
        Ap(i, 2), Ae(i, 2), At(i, 2));
end
i = alts == 20000; j = mil == 3;
fprintf('20,000 km, 3 mil: protons %.3f / %.3f, electrons %.3f / %.3f, both %.3f / %.3f (1 / 15 years)\n', ...
    rp(i, j, 1), rp(i, j, 2), re(i, j, 1), re(i, j, 2), r(i, j, 1), r(i, j, 2));
[~, ip] = max(Dp(:, 1, 1)); [~, ie] = max(De(:, 1, 1));
fprintf('Dose peaks (1 year, 2 mil): protons at %d km (%.2g MeV/g), electrons at %d km (%.2g MeV/g)\n', ...
    alts(ip), Dp(ip, 1, 1), alts(ie), De(ie, 1, 1));

%% Figures
km = alts/1000;
cols = [0.00 0.45 0.74; 0.85 0.33 0.10; 0.47 0.67 0.19; 0.49 0.18 0.56];   % 2, 3, 4, 5 mil
xt = [1 5:5:35];

% Figures 11 and 12: protons and electrons
names = {'Proton', 'Electron'}; Y = {rp, re};
for q = 1:2
    [~, ax] = newfig([100 100 596 350]);           % the printed size, 15.8 x 9.3 cm
    h = gobjects(1, nt);
    for j = 1:nt
        h(j) = plot(ax, km, Y{q}(:, j, 1), '-', 'Color', cols(j, :), 'LineWidth', 1.3);
        plot(ax, km, Y{q}(:, j, 2), '--', 'Color', cols(j, :), 'LineWidth', 1.3);
    end
    hs = plot(ax, NaN, NaN, 'k-', NaN, NaN, 'k--', 'LineWidth', 1.3);
    pmaxaxes(ax, xt, sprintf('Emcore ATJ GaAs PV Cell: %s Pmax Losses vs CMG Thickness', names{q}));
    legend(ax, [h hs'], [compose('%d mil CMG', mil) {'1 year', '15 years'}], ...
        'Location', 'southeast', 'FontSize', 9);
end

% Figure 13: protons, electrons and both, averaged over 2-5 mil
[~, ax] = newfig([100 100 596 331]);
c1 = [0.85 0.10 0.10]; c15 = [0.20 0.55 0.15];
plot(ax, km, At(:, 1), '-', 'Color', c1, 'LineWidth', 1.8, 'DisplayName', '1-year Pmax Total');
plot(ax, km, Ap(:, 1), ':', 'Color', c1, 'LineWidth', 1.6, 'DisplayName', '1-year TrP');
plot(ax, km, Ae(:, 1), '--', 'Color', c1, 'LineWidth', 1.3, 'DisplayName', '1-year TrE');
plot(ax, km, At(:, 2), '-', 'Color', c15, 'LineWidth', 1.8, 'DisplayName', '15-year Pmax Total');
plot(ax, km, Ap(:, 2), ':', 'Color', c15, 'LineWidth', 1.6, 'DisplayName', '15-year TrP');
plot(ax, km, Ae(:, 2), '--', 'Color', c15, 'LineWidth', 1.3, 'DisplayName', '15-year TrE');
pmaxaxes(ax, xt, {'Average Pmax Losses from Combined Spectra', '2 to 5 mil CMG'});
legend(ax, 'Location', 'southeast', 'FontSize', 9);

% Figure 14: NIEL dose, 1 year, 2 mil
[~, ax] = newfig([100 100 515 268]);
plot(ax, km, De(:, 1, 1), '-', 'Color', [0.12 0.33 0.48], 'LineWidth', 1.6, 'DisplayName', 'Electron Dose');
plot(ax, km, Dp(:, 1, 1), '-', 'Color', [0.93 0.49 0.19], 'LineWidth', 1.6, 'DisplayName', 'Proton Dose');
set(ax, 'YScale', 'log', 'XLim', [0 36], 'XTick', 0:5:35, 'XTickLabel', [{'0'} compose('%d,000', 5:5:35)], ...
    'YLim', [1e7 1e12], 'YTick', 10.^(7:12), 'FontSize', 9, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on', ...
    'YMinorGrid', 'off');
xlabel(ax, 'Orbital Altitude (km)', 'FontSize', 10); ylabel(ax, 'NIEL Dose (MeV/g)', 'FontSize', 10);
legend(ax, 'Location', 'northeast', 'FontSize', 9);

%% Local functions
function [f, ax] = newfig(pos)
% White figure (light theme in R2025a and later) with held axes.
f = figure('Units', 'pixels', 'Position', pos, 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end
ax = axes(f); hold(ax, 'on');
end

function pmaxaxes(ax, xt, ttl)
% Axes of the Pmax figures: altitude in thousands of km, Pmax remaining from 0 to 1.
set(ax, 'XLim', [1 36], 'XTick', xt, 'XTickLabel', compose('%d,000', xt), 'YLim', [0 1], ...
    'YTick', 0:0.1:1, 'FontSize', 9, 'Box', 'on', 'XGrid', 'on', 'YGrid', 'on');
xlabel(ax, 'Orbital Altitude (km)', 'FontSize', 10); ylabel(ax, 'EOL Pmax Remaining', 'FontSize', 10);
title(ax, ttl, 'FontSize', 10, 'FontWeight', 'bold');
end

function x = num(c)
% Numeric values of spreadsheet cells; NaN for text and empty cells.
x = NaN(size(c));
for i = 1:numel(c), if isnumeric(c{i}) && isscalar(c{i}), x(i) = double(c{i}); end, end
end
