% plot_pv_cell.m
% PV cell (n- and p-type layers, front and back contacts) driving a load, with the
% electron flow and the current: the picture on the Electrical Properties sheet of the
% Chapter 4 PV workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as pv_cell.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 611 287], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f, 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'equal', 'off');
lw = 1.4; fs = 13;
xlim(ax, [0 26]); ylim(ax, [-0.6 10.6]);
rectangle(ax, 'Position', [3 4.6 10 1.5], 'EdgeColor', 'k', 'LineWidth', lw, 'FaceColor', [0.93 0.95 1]);
rectangle(ax, 'Position', [3 1.6 10 3], 'EdgeColor', 'k', 'LineWidth', lw, 'FaceColor', [1 0.95 0.92]);
text(ax, 8, 5.35, 'n-type', 'FontSize', fs, 'HorizontalAlignment', 'center');
text(ax, 8, 3.1, 'p-type', 'FontSize', fs, 'HorizontalAlignment', 'center');
for xc = [4.2 6.6 9.0 11.4], rectangle(ax, 'Position', [xc 6.1 0.6 0.35], 'FaceColor', 'k', 'EdgeColor', 'k'); end
rectangle(ax, 'Position', [3 1.2 10 0.4], 'FaceColor', 'k', 'EdgeColor', 'k');
text(ax, 8, 0.5, 'back contact', 'FontSize', fs-1, 'HorizontalAlignment', 'center');
text(ax, 8.6, 8.6, 'front contacts', 'FontSize', fs-1, 'HorizontalAlignment', 'center'); arrow(ax, [8.6 8.1], [7.2 6.6]);
t = linspace(0, 1, 80); px = 1.0 + 3.2*t; py = 8.8 - 2.4*t + 0.18*sin(2*pi*5*t);
plot(ax, px, py, 'Color', [0.85 0.55 0], 'LineWidth', 1.3);
arrow(ax, [px(end-1) py(end-1)], [px(end)+0.15 py(end)-0.12]); text(ax, 0.3, 9.5, 'Photons', 'FontSize', fs-1);
plot(ax, [11.7 11.7], [6.45 8.6], 'k', 'LineWidth', lw); plot(ax, [11.7 21], [8.6 8.6], 'k', 'LineWidth', lw);
plot(ax, [13 21], [1.4 1.4], 'k', 'LineWidth', lw); zigzag(ax, 21, 1.4, 8.6); text(ax, 21.7, 5, 'Load', 'FontSize', fs);
arrow(ax, [14 9.3], [17 9.3]); text(ax, 14, 9.9, 'electrons', 'FontSize', fs-1);
arrow(ax, [14 0.8], [17 0.8]); text(ax, 15.2, 0.05, 'I', 'FontSize', fs, 'FontAngle', 'italic');
text(ax, 13.6, 7.3, '-', 'FontSize', fs+2); text(ax, 13.6, 2.2, '+', 'FontSize', fs); text(ax, 15, 5, 'V', 'FontSize', fs, 'FontAngle', 'italic');
print(f, fullfile(here, 'pv_cell.png'), '-dpng', '-r192');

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
