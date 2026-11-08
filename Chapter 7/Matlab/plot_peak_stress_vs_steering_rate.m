%% ============== ENHANCED PLOTTING: Peak Stress vs Steering Rate ========
% Use the rates and peak_stress_vs_rate computed earlier
% convert to MPa for readability
% Run after SBSP_Array_Oscillation_Model_with_Modal_Analysis.m (or the 1300 m^2
% version): needs rates, peak_stress_vs_rate, yield_stress, FOS and mat_label.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 7.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2018b or later, no toolboxes. Tested with R2026b.
% Inputs: the workspace of one of the array models (run it first).
% Outputs: 1 figure and a console summary.
missingVars = {};
for reqVar = {'rates', 'peak_stress_vs_rate', 'yield_stress', 'FOS', 'mat_label'}
    if ~exist(reqVar{1}, 'var'), missingVars{end+1} = reqVar{1}; end %#ok<SAGROW>
end
if ~isempty(missingVars)
    error('Run SBSP_Array_Oscillation_Model_with_Modal_Analysis.m first (missing: %s).', strjoin(missingVars, ', '));
end
steering_rate = rates;                       % [deg/s]
peak_stress_mpa = peak_stress_vs_rate/1e6;   % convert Pa -> MPa
% rates whose tip deflection exceeds 10% of the array length (small-deflection
% model not accurate), if the array model provides the deflections
if exist('peak_tip_vs_rate', 'var') && exist('L_total', 'var')
    large_defl = peak_tip_vs_rate > 0.1 * L_total;
else
    large_defl = false(size(steering_rate));
end

% allowable stress (MPa) based on material and FOS already in workspace
allowable_stress_mpa = (yield_stress / FOS) / 1e6;

figure('Name','Peak Stress vs Rate (enhanced)','NumberTitle','off');
clf; hold on; grid on; box on;
set(gcf,'Color','w');

% Plot simulation points
hData = plot(steering_rate, peak_stress_mpa, 'bo-', 'LineWidth', 1.8, ...
    'MarkerFaceColor', 'b', 'DisplayName','Simulation Data');
hLarge = gobjects(0);
if any(large_defl)
    hLarge = plot(steering_rate(large_defl), peak_stress_mpa(large_defl), 'kx', ...
        'MarkerSize', 12, 'LineWidth', 1.8);
end

xlabel('Steering rate [deg/s]');
ylabel('Peak stress [MPa]');
title(sprintf('Peak Stress vs Steering Rate (%s)', mat_label),'Interpreter','none');
set(gca,'FontSize',12);

% Plot allowable limit
fatigue_mpa = 96.5;   % fatigue strength of Al 6061-T6 at 5e8 cycles (the book's Figure 14)
hFat = yline(fatigue_mpa, '-', sprintf('Fatigue strength %.1f MPa (5\\times10^8 cycles)', fatigue_mpa), ...
    'Color', [0.93 0.47 0.13], 'LineWidth', 1.8, 'LabelHorizontalAlignment', 'left');
hAllow = yline(allowable_stress_mpa, 'r--', 'LineWidth', 1.4);
hAllow.Label = 'Allowable (yield/FOS)';
hAllow.LabelHorizontalAlignment = 'right';
hAllow.LabelVerticalAlignment = 'bottom';

% Add shaded safety region under allowable
x_fill = [min(steering_rate) max(steering_rate) max(steering_rate) min(steering_rate)];
y_fill = [0 0 allowable_stress_mpa allowable_stress_mpa];
hfill = fill(x_fill, y_fill, [1 0.8 0.8], 'EdgeColor','none', 'FaceAlpha',0.25);

% Linear trendline (fit) and plot
if numel(steering_rate) >= 2 && any(~isnan(peak_stress_mpa))
    p = polyfit(steering_rate, peak_stress_mpa, 1);
    fit_x = linspace(min(steering_rate), max(steering_rate), 200);
    fit_y = polyval(p, fit_x);
    hfit = plot(fit_x, fit_y, 'k--', 'LineWidth', 1.2, 'DisplayName','Linear fit');
else
    p = [0 0]; fit_x = []; fit_y = []; hfit = gobjects(0);
end

% Mark the maximum stress point and annotate
[maxStress, idxMax] = max(peak_stress_mpa);
if maxStress == 0
    % avoid division by zero: annotate differently
    safety_margin = Inf;
    text_x = steering_rate(end);
    text_y = max(peak_stress_mpa) + allowable_stress_mpa*0.02;
    text(text_x, text_y, sprintf('Max stress = %.2f MPa', maxStress), ...
        'FontSize',11,'FontWeight','bold','HorizontalAlignment','right');
else
    maxRate = steering_rate(idxMax);
    safety_margin = allowable_stress_mpa / (maxStress + eps);
    % plot marker
    plot(maxRate, maxStress, 'rs','MarkerFaceColor','r','MarkerSize',8);
    % text slightly above the point (adjust offset if needed)
    txt = {sprintf('Max stress = %.2f MPa', maxStress), sprintf('Margin = %.1f\\times (allowable / peak)',safety_margin)};
    if large_defl(idxMax)
        txt{end+1} = 'not accurate: tip deflection > 10% of length';
    end
    text(max(steering_rate), 0.72*allowable_stress_mpa, txt, ...   % in the band below the allowable line
        'FontSize',11,'FontWeight','bold','HorizontalAlignment','right','VerticalAlignment','middle');
end

legendHandles = [hData, hfit, hAllow, hFat];
legendEntries = {'Simulation Data','Linear fit','Allowable (yield/FOS)','Fatigue strength'};
if isempty(hfit), legendEntries(2) = []; end
if ~isempty(hLarge)
    legendHandles(end+1) = hLarge;
    legendEntries{end+1} = 'Tip deflection > 10% of length';
end
legend(legendHandles, legendEntries, 'Location','northwest');

% tighten y-limits to show margin clearly
ymaxPlot = max([allowable_stress_mpa*1.05, max(peak_stress_mpa)*1.4 + 0.01]);
ylim([0, ymaxPlot]);

% Optional arrow annotation pointing at the max point. annotation() works in
% normalized FIGURE units, so map the data point through the axes position.
% nice grid and minor ticks
grid on; box on; set(gca,'XMinorTick','on','YMinorTick','on');

fprintf('Plot done. Max stress = %.3f MPa, Allowable (yield/FOS) = %.3f MPa, Margin (allowable/peak) = %.2f\n',...
    maxStress, allowable_stress_mpa, safety_margin);
if any(large_defl)
    fprintf(['Note: at %s deg/s the tip deflection exceeds 10%% of the array length; ' ...
        'the small-deflection model is not accurate there.\n'], strjoin(compose('%g', steering_rate(large_defl)), ', '));
end
