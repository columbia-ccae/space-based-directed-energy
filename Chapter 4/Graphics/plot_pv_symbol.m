% plot_pv_symbol.m
% Circuit symbol of a PV source in sunlight driving a load: the picture on the
% Electrical Properties sheet of the Chapter 4 PV workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as pv_symbol.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 290 235], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f, 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'equal', 'off');
lw = 1.4; fs = 13;
xlim(ax, [0 11.8]); ylim(ax, [0.6 7.6]);
th = linspace(0, 2*pi, 100); plot(ax, 1.2 + 0.6*cos(th), 6.4 + 0.6*sin(th), 'k', 'LineWidth', 1.1);
for a = linspace(0, 2*pi, 9), plot(ax, 1.2 + [0.75 1.05]*cos(a), 6.4 + [0.75 1.05]*sin(a), 'k', 'LineWidth', 1); end
arrow(ax, [1.9 5.7], [2.9 4.5]);
plot(ax, 3.6 + 0.9*cos(th), 3.75 + 0.9*sin(th), 'k', 'LineWidth', lw);
text(ax, 3.6, 3.75, 'PV', 'FontSize', fs-1, 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
text(ax, 3.45, 4.35, '+', 'FontSize', fs-3); text(ax, 3.5, 3.05, '-', 'FontSize', fs-1);
plot(ax, [3.6 3.6], [4.65 6], 'k', 'LineWidth', lw); plot(ax, [3.6 3.6], [1.5 2.85], 'k', 'LineWidth', lw);
plot(ax, [3.6 7], [6 6], 'k', 'LineWidth', lw); plot(ax, [3.6 7], [1.5 1.5], 'k', 'LineWidth', lw);
plot(ax, 7, 6, 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'w'); plot(ax, 7, 1.5, 'ko', 'MarkerSize', 5, 'MarkerFaceColor', 'w');
arrow(ax, [4.6 6.5], [6.1 6.5]); text(ax, 5.1, 7.1, 'I', 'FontSize', fs, 'FontAngle', 'italic');
text(ax, 6.8, 6.9, 'V', 'FontSize', fs, 'FontAngle', 'italic');
text(ax, 6.7, 5.3, '+', 'FontSize', fs); text(ax, 6.7, 2.2, '-', 'FontSize', fs+2);
plot(ax, [7.2 9.2], [6 6], 'k', 'LineWidth', lw); plot(ax, [7.2 9.2], [1.5 1.5], 'k', 'LineWidth', lw);
zigzag(ax, 9.2, 1.5, 6); text(ax, 9.7, 3.75, 'Load', 'FontSize', fs-1);
print(f, fullfile(here, 'pv_symbol.png'), '-dpng', '-r192');

function arrow(ax, p0, p1)
% Line from p0 to p1 with a filled head at p1.
d = p1 - p0; L = norm(d); u = d/L; n = [-u(2) u(1)]; h = min(0.45, 0.35*L); w = 0.22;
plot(ax, [p0(1) p1(1)-u(1)*h], [p0(2) p1(2)-u(2)*h], 'k', 'LineWidth', 1.2);
b = p1 - u*h;
patch(ax, [p1(1) b(1)+n(1)*w b(1)-n(1)*w], [p1(2) b(2)+n(2)*w b(2)-n(2)*w], 'k', 'EdgeColor', 'k');
end

function zigzag(ax, x, y0, y1)
% Vertical resistor between y0 and y1 at x.
m = (y0 + y1)/2; L = 2.0; ys = linspace(m-L/2, m+L/2, 9); xs = x + 0.35*[0 1 -1 1 -1 1 -1 1 0];
plot(ax, [x x], [y0 m-L/2], 'k', 'LineWidth', 1.4); plot(ax, xs, ys, 'k', 'LineWidth', 1.4);
plot(ax, [x x], [m+L/2 y1], 'k', 'LineWidth', 1.4);
end
