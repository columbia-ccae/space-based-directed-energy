% earth_space_losses_two_sites.m
% Earth-space propagation losses (ITU-R P.618, total attenuation) vs elevation angle at
% the power-beaming frequencies 2.45, 5.8 and 10 GHz, for the two receiver sites of
% Chapter 10: Columbia University (New York) and Northern Bahr el Ghazal (South Sudan).
% Losses exceeded 1 % of an average year; elevation 5-90 deg (the range of P.618).
% The console also lists 30 and 55 GHz for comparison (not plotted).
% Reproduces the book's Figure 16 (written October 2026).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox. Tested
%   with R2026b.
% Inputs: ITU-R digital maps (downloaded once by get_itu_maps.m).
% Outputs: 1 figure and a console table.

get_itu_maps();   % downloads (once) and adds the ITU-R P.618 digital maps to the path
f_GHz = [2.45 5.8 10];        % plotted frequencies [GHz]
f_cmp = [30 55];              % listed for comparison [GHz]
sites = {'Columbia University', 40.8075, -73.9626
         'South Sudan',         6.8770,  31.3070};
p = 1;                        % annual exceedance [%]
el = 5:1:90;                  % elevation angles [deg]
% Site parameters (station height, temperature, pressure, water vapour, rain rate,
% cloud content) come from the ITU-R digital maps for each latitude and longitude.

fAll = [f_GHz f_cmp];
At = zeros(numel(fAll), numel(el), size(sites, 1));
for s = 1:size(sites, 1)
    L = p618_losses(sites{s, 2}, sites{s, 3}, fAll*1e9, el, p);
    At(:, :, s) = L.At;
end

show = [5 10 20 30 45 90];
[~, idx] = ismember(show, el);
fprintf('Total attenuation [dB] exceeded %g %% of the year, at elevations %s deg:\n', p, mat2str(show));
for s = 1:size(sites, 1)
    for k = 1:numel(fAll)
        fprintf('  %-20s %5.2f GHz: %s   (mean over 5-90 deg %.1f dB)\n', sites{s, 1}, fAll(k), ...
            sprintf('%7.2f', At(k, idx, s)), mean(At(k, :, s)));
    end
end

figure('Name', 'Earth-space losses vs elevation', 'Position', [100 100 900 520]);
colors = [0.30 0.65 0.20; 0.00 0.60 0.85; 0.95 0.65 0.10];
styles = {'-', '--'};
hold on;
for s = 1:size(sites, 1)
    for k = 1:numel(f_GHz)
        plot(el, At(k, :, s), styles{s}, 'Color', colors(k, :), 'LineWidth', 1.8, ...
            'DisplayName', sprintf('%g GHz, %s', f_GHz(k), sites{s, 1}));
    end
end
grid on; xlim([0 90]); xticks(0:10:90);
xlabel('Elevation angle (degrees)'); ylabel('Attenuation (dB)');
title(sprintf('Earth-space propagation losses (ITU-R P.618, exceeded %g %% of the year)', p));
legend('Location', 'northeast');
