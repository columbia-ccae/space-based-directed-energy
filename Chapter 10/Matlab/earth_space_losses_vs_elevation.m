% earth_space_losses_vs_elevation.m
% Why low elevation angles cost so much: gaseous, cloud, rain and scintillation
% attenuation (ITU-R P.618) and their total vs elevation angle, 5-90 deg, at one
% receiver site and frequency (default: South Sudan, 30 GHz), exceeded 1 % of an
% average year. The components are taken at the percentages that enter the total
% (see p618_losses.m).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox. Tested
%   with R2026b.
% Inputs: ITU-R digital maps (downloaded once by get_itu_maps.m); parameters below.
% Outputs: 1 figure and a console table.

get_itu_maps();   % downloads (once) and adds the ITU-R P.618 digital maps to the path
site = {'South Sudan', 6.8770, 31.3070};   % name, latitude [deg N], longitude [deg E]
f_GHz = 30;                   % frequency [GHz]
p = 1;                        % annual exceedance [%]
el = 5:1:90;                  % elevation angles [deg]

L = p618_losses(site{2}, site{3}, f_GHz*1e9, el, p);

names = {'gases', 'clouds', 'rain', 'scintillation', 'total'};
fields = {'Ag', 'Ac', 'Ar', 'As', 'At'};
show = [5 10 20 30 45 90];
[~, idx] = ismember(show, el);
fprintf('%s, %g GHz: losses [dB] exceeded %g %% of the year\n', site{1}, f_GHz, p);
fprintf('  %-15s%s\n', 'elevation [deg]', sprintf('%8d', show));
for k = 1:numel(fields)
    fprintf('  %-15s%s\n', names{k}, sprintf('%8.2f', L.(fields{k})(idx)));
end

figure('Name', 'Earth-space losses vs elevation', 'Position', [100 100 800 480]);
hold on;
for k = 1:4
    plot(el, L.(fields{k}), '--', 'LineWidth', 1.2, 'DisplayName', names{k});
end
plot(el, L.At, 'k-', 'LineWidth', 2, 'DisplayName', names{5});
grid on; xlim([0 90]); xticks(0:10:90);
xlabel('Elevation angle (degrees)'); ylabel('Attenuation (dB)');
title(sprintf('Earth-space losses at %g GHz, %s (exceeded %g %% of the year)', f_GHz, site{1}, p));
legend('Location', 'northeast');
