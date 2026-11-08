% plot_diode.m
% p-n junction diode, diode symbol and diode characteristic: the picture on the
% Electrical Properties sheet of the Chapter 4 PV workbook.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: 1 figure, saved as diode.png in this folder.

here = fileparts(mfilename('fullpath'));
f = figure('Units', 'pixels', 'Position', [100 100 689 243], 'Color', 'w');
if isprop(f, 'Theme'), f.Theme = 'light'; end      % R2025a and later: no dark theme in print
set(f, 'DefaultAxesFontName', 'Arial', 'DefaultTextFontName', 'Arial');
ax = axes(f, 'Position', [0 0 1 1]); hold(ax, 'on'); axis(ax, 'equal', 'off');
lw = 1.4; fs = 13;
xlim(ax, [0.5 28.5]); ylim(ax, [-0.6 10]);
% (a) p-n junction
rectangle(ax, 'Position', [2 5 2 2], 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', 'k', 'LineWidth', lw);
rectangle(ax, 'Position', [2 3 2 2], 'FaceColor', [0.82 0.82 0.82], 'EdgeColor', 'k', 'LineWidth', lw);
text(ax, 1.4, 6, 'p', 'FontSize', fs, 'FontAngle', 'italic', 'HorizontalAlignment', 'center');
text(ax, 1.4, 4, 'n', 'FontSize', fs, 'FontAngle', 'italic', 'HorizontalAlignment', 'center');
plot(ax, [3 3], [7 8.8], 'k', 'LineWidth', lw); plot(ax, [3 3], [1.2 3], 'k', 'LineWidth', lw);
plot(ax, 3, 8.9, 'ko', 'MarkerSize', 4); plot(ax, 3, 1.1, 'ko', 'MarkerSize', 4);
arrow(ax, [2.2 8.6], [2.2 7.6]); text(ax, 1.4, 8.4, 'I_d', 'FontSize', fs, 'FontAngle', 'italic');
brace(ax, 5, 1.5, 8.5); text(ax, 5.3, 8.2, '+', 'FontSize', fs); text(ax, 5.3, 1.8, '-', 'FontSize', fs+2);
text(ax, 5.9, 5, 'V_d', 'FontSize', fs, 'FontAngle', 'italic');
text(ax, 3.8, 0.2, '(a) p-n junction', 'FontSize', fs-1, 'HorizontalAlignment', 'center');
% (b) diode symbol
x0 = 10; plot(ax, [x0 x0], [1.2 4.2], 'k', 'LineWidth', lw); plot(ax, [x0 x0], [5.8 8.8], 'k', 'LineWidth', lw);
patch(ax, [x0-0.8 x0+0.8 x0], [5.8 5.8 4.4], 'k'); plot(ax, [x0-0.8 x0+0.8], [4.3 4.3], 'k', 'LineWidth', 2);
plot(ax, x0, 8.9, 'ko', 'MarkerSize', 4); plot(ax, x0, 1.1, 'ko', 'MarkerSize', 4);
arrow(ax, [x0-0.8 8.6], [x0-0.8 7.6]); text(ax, x0-1.8, 8.4, 'I_d', 'FontSize', fs, 'FontAngle', 'italic');
brace(ax, x0+2, 1.5, 8.5); text(ax, x0+2.3, 8.2, '+', 'FontSize', fs); text(ax, x0+2.3, 1.8, '-', 'FontSize', fs+2);
text(ax, x0+2.9, 5, 'V_d', 'FontSize', fs, 'FontAngle', 'italic');
text(ax, x0+0.8, 0.2, '(b) diode symbol', 'FontSize', fs-1, 'HorizontalAlignment', 'center');
% (c) characteristic curve (shape only, not to scale)
ox = 19.5; oy = 3.5;
arrow(ax, [15.5 oy], [25.5 oy]); arrow(ax, [ox 1.5], [ox 9.5]);
v = linspace(-3.8, 1.55, 400); i = 0.12*(exp(2.6*v) - 1); keep = oy + i < 9.3;
plot(ax, ox + v(keep), oy + i(keep), 'k', 'LineWidth', 1.8);
text(ax, 25.2, 2.7, 'V_d', 'FontSize', fs, 'FontAngle', 'italic'); text(ax, ox+0.3, 9.3, 'I_d', 'FontSize', fs, 'FontAngle', 'italic');
plot(ax, [ox-2.6 ox-2.6], [oy-0.12 oy-1.2], 'k', 'LineWidth', 0.8); text(ax, ox-3.1, oy-1.6, '-I_0', 'FontSize', fs-1, 'FontAngle', 'italic');
text(ax, ox+2.1, 6.4, 'I_d = I_0 (e^{qV_d/kT} - 1)', 'FontSize', fs-1, 'FontAngle', 'italic');
text(ax, ox+0.6, 0.2, '(c) diode characteristic', 'FontSize', fs-1, 'HorizontalAlignment', 'center');
print(f, fullfile(here, 'diode.png'), '-dpng', '-r192');

function arrow(ax, p0, p1)
% Line from p0 to p1 with a filled head at p1.
d = p1 - p0; L = norm(d); u = d/L; n = [-u(2) u(1)]; h = min(0.45, 0.35*L); w = 0.22;
plot(ax, [p0(1) p1(1)-u(1)*h], [p0(2) p1(2)-u(2)*h], 'k', 'LineWidth', 1.2);
b = p1 - u*h;
patch(ax, [p1(1) b(1)+n(1)*w b(1)-n(1)*w], [p1(2) b(2)+n(2)*w b(2)-n(2)*w], 'k', 'EdgeColor', 'k');
end

function brace(ax, x, y0, y1)
% Right-facing bracket from y0 to y1.
t = linspace(0, 1, 200);
plot(ax, x + 0.45*sin(pi*t).^0.3, y0 + (y1-y0)*t, 'k', 'LineWidth', 1.1);
end
