% battery_orbital_thermal_profiles.m
% Illustrative battery temperature profiles over one day for LEO (700 km), MEO (20,000 km)
% and GEO (35,786 km) orbits: about 320 K in sunlight, with a cosine-shaped dip to about 260 K
% during the eclipse. The eclipse is the longest of the year (Sun in the orbit plane,
% cylindrical shadow), so its share of the orbit falls with altitude and the GEO profile
% is mostly flat, as described in the book (Chapter 6, Figure 15).
% Revised October 2026: the dip lasts as long as the eclipse; periods from the altitudes.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary.
clear; clc; close all;

% Orbits (altitude in km)
names = {'LEO', 'MEO', 'GEO'};
alt_km = [700, 20000, 35786];

% Temperature model
T_max = 320;   % sunlit temperature (K)
T_min = 260;   % temperature at mid-eclipse (K)

Re = 6378.137;      % km, Earth radius
mu = 398600.4418;   % km^3/s^2

figure;
hold on;
t = linspace(0, 1440, 20000);                % one day [min]
h = gobjects(1, numel(alt_km));
colors = lines(numel(alt_km));              % LEO blue, MEO red, GEO yellow
for k = numel(alt_km):-1:1                   % LEO drawn last (on top)
    r = Re + alt_km(k);
    T_orbit = 2*pi*sqrt(r^3/mu)/60;          % orbital period [min]
    f_ecl = asin(Re/r)/pi;                    % eclipse fraction of the orbit
    % eclipse centred on mid-orbit; cosine-shaped dip from T_max to T_min and back
    t_ecl = f_ecl*T_orbit;
    x = (mod(t, T_orbit) - (T_orbit - t_ecl)/2) / t_ecl;   % 0..1 across each eclipse
    temp = T_max * ones(size(t));
    in = x >= 0 & x <= 1;
    temp(in) = T_max - (T_max - T_min) * (1 - cos(2*pi*x(in)))/2;
    h(k) = plot(t, temp, 'Color', colors(k,:), 'LineWidth', 2);
    fprintf('%s (%5.0f km): period %6.1f min, eclipse %5.1f min (%4.1f %% of the orbit)\n', ...
        names{k}, alt_km(k), T_orbit, t_ecl, 100*f_ecl);
end

xlabel('Time [min]');
ylabel('Temperature [K]');
title('Orbital Thermal Profiles: LEO vs MEO vs GEO');

legend(h, names, 'Location', 'southoutside', 'Orientation', 'horizontal');

% Axis limits
xlim([0 1440]);  % one day
ylim([250 330]);  % show the full thermal range

grid on;
