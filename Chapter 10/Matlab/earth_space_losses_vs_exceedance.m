% earth_space_losses_vs_exceedance.m
% Link margin vs availability for space-to-Earth power beaming: the total
% Earth-space loss (ITU-R P.618) exceeded p % of an average year, p = 0.001-5 %, at
% the power-beaming frequencies 2.45, 5.8 and 10 GHz and 30 deg elevation (the
% book's 30 deg LOS cone), for the two receiver sites of Chapter 10: Columbia
% University (New York) and South Sudan. A beam that must deliver power 100 - p % of
% the year needs this much margin. The console lists the margins for 99, 99.9 and
% 99.99 % availability and the loss components at 10 GHz.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox. Tested
%   with R2026b.
% Inputs: ITU-R digital maps (downloaded once by get_itu_maps.m); parameters below.
% Outputs: 1 figure and a console table.

get_itu_maps();   % downloads (once) and adds the ITU-R P.618 digital maps to the path
sites = {'Columbia University', 40.8075, -73.9626
         'South Sudan',         6.8770,  31.3070};
f_GHz = [2.45 5.8 10];        % power-beaming frequencies [GHz]
el = 30;                      % elevation angle [deg]
p = logspace(-3, log10(5), 25);   % annual exceedance [%], 0.001-5 %
pTable = [1 0.1 0.01];        % listed: availability 99, 99.9, 99.99 %

nS = size(sites, 1);
At = zeros(numel(f_GHz), numel(p), nS);
for s = 1:nS
    for n = 1:numel(p)
        L = p618_losses(sites{s, 2}, sites{s, 3}, f_GHz*1e9, el, p(n));
        At(:, n, s) = L.At;
    end
end

fprintf('Total loss [dB] at %g deg elevation, exceeded p %% of the year\n', el);
fprintf('  %-20s %9s%s\n', '', 'p =', sprintf('%9g %%', pTable));
fprintf('  %-20s %9s%s\n', '', 'avail. =', sprintf('%9g %%', 100 - pTable));
for s = 1:nS
    for k = 1:numel(f_GHz)
        Lk = arrayfun(@(q) p618_losses(sites{s, 2}, sites{s, 3}, f_GHz(k)*1e9, el, q).At, pTable);
        fprintf('  %-20s %5.2f GHz%s\n', sites{s, 1}, f_GHz(k), sprintf('%11.2f', Lk));
    end
end
fprintf('Components at 10 GHz, p = %g %% [dB]:\n', pTable(end));
for s = 1:nS
    L = p618_losses(sites{s, 2}, sites{s, 3}, 10e9, el, pTable(end));
    fprintf('  %-20s gases %.2f, clouds %.2f, rain %.2f, scintillation %.2f, total %.2f\n', ...
        sites{s, 1}, L.Ag, L.Ac, L.Ar, L.As, L.At);
end

figure('Name', 'Earth-space loss vs exceedance', 'Position', [100 100 900 520]);
colors = [0.30 0.65 0.20; 0.00 0.60 0.85; 0.95 0.65 0.10];
styles = {'-', '--'};
for s = 1:nS
    for k = 1:numel(f_GHz)
        semilogx(p, At(k, :, s), styles{s}, 'Color', colors(k, :), 'LineWidth', 1.8, ...
            'DisplayName', sprintf('%g GHz, %s', f_GHz(k), sites{s, 1}));
        hold on;
    end
end
grid on; xlim([min(p) max(p)]);
xlabel('Annual exceedance p (%)   [availability 100 - p %]'); ylabel('Total loss (dB)');
title(sprintf('Margin needed for space-to-Earth beaming at %g deg elevation (ITU-R P.618)', el));
legend('Location', 'northeast');
