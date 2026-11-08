% battery_degradation_across_orbits.m
% Capacity fade of a Li-ion battery over a 10-year mission in LEO, MEO and GEO, from
% the depth of discharge (DoD) and the number of eclipse cycles per year.
%
% The fade per cycle grows with DoD as fade = f80*(DoD/0.8)^b, fitted to two
% reference points for commercial Li-ion cells: about 450 cycles to 80 % capacity
% at 80 % DoD and about 5000 cycles at 20 % DoD. Typical orbits (illustrative):
%   LEO: about 5500 eclipses per year (about 15 orbits a day), shallow DoD (25 %);
%   MEO (20,000 km): about 110 eclipses per year in two eclipse seasons, DoD 50 %;
%   GEO: about 90 eclipses per year in two 45-day seasons, deep DoD (70 %).
% Per cycle, GEO fades fastest (deepest discharge); per year, LEO fades fastest
% (most cycles). With these commercial-cell figures a LEO battery loses 20 % of its
% capacity within a year, which is why LEO missions use space-grade cells and low
% DoD. Calendar ageing and temperature are not modelled; the fade is linear.
% Revised October 2026: fade per cycle from the DoD instead of fixed rates.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary.
clear; clc; close all;

% Fade per cycle vs depth of discharge (two reference points)
cycles_80DoD = 450;      % cycles to 80 % capacity at 80 % DoD
cycles_20DoD = 5000;     % cycles to 80 % capacity at 20 % DoD
f80 = 0.2/cycles_80DoD;  % capacity loss per cycle at 80 % DoD
f20 = 0.2/cycles_20DoD;  % capacity loss per cycle at 20 % DoD
b = log(f80/f20)/log(0.8/0.2);                 % fade ~ DoD^b
fade_per_cycle = @(DoD) f80*(DoD/0.8).^b;

% Orbits (illustrative)
orbits = {'LEO', 'MEO', 'GEO'};
DoD = [0.25, 0.50, 0.70];                      % depth of discharge per eclipse
cycles_per_year = [5500, 110, 90];             % eclipse (charge/discharge) cycles per year

years = linspace(0, 10, 1001);
figure; hold on;
fprintf('Fade per cycle ~ DoD^%.2f\n', b);
for i = 1:numel(orbits)
    f = fade_per_cycle(DoD(i));
    capacity = max(1 - f*cycles_per_year(i)*years, 0);
    plot(years, capacity, 'LineWidth', 2);
    fprintf('%s: DoD %.0f %%, %d cycles/yr, fade %.2e per cycle, 80 %% capacity after %.1f years, capacity after 10 years %.2f\n', ...
        orbits{i}, 100*DoD(i), cycles_per_year(i), f, 0.2/(f*cycles_per_year(i)), capacity(end));
end

xlabel('Mission time (years)');
ylabel('Remaining Capacity Fraction');
title('Battery Degradation Across Orbits');
legend(compose('%s (DoD %.0f %%, %d cycles/yr)', string(orbits(:)), 100*DoD(:), cycles_per_year(:)), 'Location', 'southwest');
ylim([0 1]);
yline(0.8, 'k:', 'End of life (80 %)', 'LabelHorizontalAlignment', 'right', 'HandleVisibility', 'off');
grid on;
