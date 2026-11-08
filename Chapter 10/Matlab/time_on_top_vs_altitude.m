% time_on_top_vs_altitude.m
% Case 1 of Chapter 10 (Figure 9): time on top (ToT) of a single satellite over a receiver
% site as a function of orbital altitude, 1000-36,000 km, for the book's "LOS cones":
% minimum elevation 0, 10 and 30 deg (180, 160 and 120 deg cones). ToT is the share of
% the simulated time in which the satellite is above the minimum elevation.
% Orbit as in space_to_earth_beaming_latency_tot.m: 55 deg inclination, e = 0.005,
% RAAN 90 deg; site Columbia University. Two-body propagation (no drag or J2).
% Reproduces the book's Figure 9 (written October 2026).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox or the
%   Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console table.

startTime = datetime(2024,12,12,0,0,0);
durationDays = 365;           % simulated time [days]; the book compares 30, 180 and 365. Near
                              % the synchronous altitudes (about 20,000 and 36,000 km) the ground
                              % track drifts slowly, so a 30-day run depends on the start position
sampleTime = 300;             % s
alt_km = 1000:1000:36000;     % orbital altitudes [km]
masks = [0 10 30];            % minimum elevation [deg]: 180, 160 and 120 deg LOS cones
site = [40.8075 -73.9626];    % Columbia University (latitude, longitude) [deg]
Re = 6378137;                 % Earth's equatorial radius [m]

sc = satelliteScenario(startTime, startTime + days(durationDays), sampleTime);
n = numel(alt_km);
sats = satellite(sc, Re + alt_km*1e3, 0.005*ones(1,n), 55*ones(1,n), 90*ones(1,n), ...
                 zeros(1,n), zeros(1,n));
gs = groundStation(sc, site(1), site(2), Name="Columbia University");

[~, el] = aer(gs, sats);      % elevation [deg], one row per satellite
tot = zeros(n, numel(masks));
for m = 1:numel(masks)
    tot(:, m) = 100*mean(el >= masks(m), 2);
end

fprintf('Time on top over %d days at %s (%d s steps), single satellite at 55 deg:\n', ...
    durationDays, gs.Name, sampleTime);
fprintf('%10s %14s %14s %14s\n', 'alt [km]', '0 deg (180)', '10 deg (160)', '30 deg (120)');
fprintf('%10d %13.1f%% %13.1f%% %13.1f%%\n', [alt_km; tot']);
book = [10000 28; 20000 35; 36000 41];    % book, 180 deg cone (Chapter 10, Case 1)
fprintf('\n180 deg cone vs the book:');
for k = 1:size(book, 1)
    fprintf('  %d km %.1f %% (book %d %%);', book(k,1), tot(alt_km == book(k,1), 1), book(k,2));
end
fprintf('\n');

figure('Name', 'Time on top vs altitude', 'Position', [100 100 900 520]);
plot(alt_km, tot, '-o', 'LineWidth', 1.5, 'MarkerSize', 4);
grid on; xlim([0 37000]);
xlabel('Orbital altitude [km]'); ylabel('Time on top (ToT) [%]');
legend('180\circ LOS cone (0\circ minimum elevation)', '160\circ LOS cone (10\circ)', ...
       '120\circ LOS cone (30\circ)', 'Location', 'southeast');
title(sprintf('Overhead time for a single satellite over %s (%d days)', gs.Name, durationDays));
