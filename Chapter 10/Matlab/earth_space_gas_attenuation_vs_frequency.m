% earth_space_gas_attenuation_vs_frequency.m
% Gaseous attenuation (oxygen and water vapour, ITU-R P.618/P.676) vs frequency,
% 2-55 GHz, at 5 deg elevation, exceeded 10 % of an average year, for the South
% Sudan receiver site: the book's Figure 15. The power-beaming frequencies 2.45, 5.8
% and 10 GHz are marked; the water-vapour line near 22 GHz and the oxygen band
% around 60 GHz show why they are preferred.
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
el = 5;                       % elevation angle [deg]
p = 10;                       % annual exceedance of the gaseous attenuation [%]
f_GHz = 2:1:55;               % frequencies [GHz], as in the book's Figure 15
f_beam = [2.45 5.8 10];       % power-beaming frequencies, marked [GHz]

L = p618_losses(site{2}, site{3}, f_GHz*1e9, el, p);
Lb = p618_losses(site{2}, site{3}, f_beam*1e9, el, p);

fprintf('%s, %g deg elevation: gaseous attenuation exceeded %g %% of the year\n', site{1}, el, p);
for f = [2 22 23 30 50 55]
    fprintf('  %5.2f GHz %8.2f dB\n', f, L.Ag(f_GHz == f));
end
for k = 1:numel(f_beam)
    fprintf('  %5.2f GHz %8.2f dB  (power beaming)\n', f_beam(k), Lb.Ag(k));
end

figure('Name', 'Gaseous attenuation vs frequency', 'Position', [100 100 800 480]);
loglog(f_GHz, L.Ag, 'LineWidth', 1.8);
hold on;
loglog(f_beam, Lb.Ag, 'o', 'MarkerSize', 7, 'LineWidth', 1.5);
grid on; xlim([2 55]); xticks([2 2.45 5.8 10 20 30 55]);
legend('gaseous attenuation', 'power-beaming frequencies', 'Location', 'northwest');
xlabel('Frequency (GHz)'); ylabel('Gaseous attenuation (dB)');
title(sprintf('Gaseous attenuation at %g\\circ elevation, %s', el, site{1}));
