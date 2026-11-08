% sbs_constellation_space_to_earth.m
% Case 2 of Chapter 10 (Figures 10-11): a constellation of 24 SBSP satellites in three
% orbital planes (8 per plane; a Walker delta pattern 24/3/1) at 20,000 km altitude and
% 55 deg inclination, beaming to three receiver sites - Fallujah (Iraq), Columbia
% University and South Sudan - over 30 days: how many satellites each site sees above
% its elevation mask, and how often it sees at least 6, 8 or 10 of them.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox and
%   Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure (the first day, as in the book) and a console table; 3-D viewer
%   in a desktop session. Runtime about 2-3 minutes.

startTime = datetime(2024,3,1,0,0,0);
duration = days(30);
sampleTime = 60;              % s
a = 26378e3;                  % semi-major axis [m] (20,000 km altitude)
ecc = 0.0005;                 % eccentricity
inc = 55;                     % inclination [deg]
nPlanes = 3;                  % orbital planes
perPlane = 8;                 % satellites per plane
phasing = 1;                  % Walker phasing factor F
sites = {'Fallujah, Iraq',      33.3444,  43.7813
         'Columbia University', 40.8075, -73.9626
         'South Sudan',         6.8770,   31.3070};
minEl = 0;                    % elevation mask [deg] (the book's 180 deg LOS cone)
nMin = [6 8 10];              % listed: share of time with at least nMin satellites
plotDays = 1;                 % days shown in the figure (the statistics cover the whole run)

% Walker delta pattern: the planes are spread evenly in RAAN and the satellites
% evenly within each plane; adjacent planes are shifted by phasing*360/T in anomaly.
T = nPlanes*perPlane;
[iSat, iPlane] = ndgrid(0:perPlane-1, 0:nPlanes-1);
raan = 360/nPlanes*iPlane(:);
nu = mod(360/perPlane*iSat(:) + phasing*360/T*iPlane(:), 360);

sc = satelliteScenario(startTime, startTime + duration, sampleTime);
sats = satellite(sc, a*ones(T,1), ecc*ones(T,1), inc*ones(T,1), raan, zeros(T,1), nu, ...
    Name="SBSP " + (1:T));

nS = size(sites, 1);
nView = cell(nS, 1);
passMin = zeros(nS, 1);
for s = 1:nS
    gs = groundStation(sc, sites{s, 2}, sites{s, 3}, Name=sites{s, 1}, MinElevationAngle=minEl);
    ac = access(gs, sats);
    [inView, t] = accessStatus(ac);          % T x N: satellite k in view at each step
    nView{s} = sum(inView, 1);
    passMin(s) = mean(accessIntervals(ac).Duration)/60;
end

fprintf('%d satellites (%d planes, %g deg), %s + %d days, elevation mask %g deg\n', ...
    T, nPlanes, inc, string(startTime, 'yyyy-MM-dd'), days(duration), minEl);
fprintf('  %-20s %6s %5s %5s %10s%s\n', 'site', 'mean', 'min', 'max', 'pass [min]', ...
    sprintf('   >= %d sat', nMin));
for s = 1:nS
    fprintf('  %-20s %6.1f %5d %5d %10.0f%s\n', sites{s, 1}, mean(nView{s}), min(nView{s}), ...
        max(nView{s}), passMin(s), sprintf('%9.1f %%', arrayfun(@(n) 100*mean(nView{s} >= n), nMin)));
end

figure('Name', 'Constellation coverage', 'Position', [100 100 900 650]);
for s = 1:nS
    subplot(nS, 1, s);
    k = t <= t(1) + days(plotDays);
    stairs(t(k), nView{s}(k), 'LineWidth', 1);
    grid on; ylim([0 max(cellfun(@max, nView)) + 1]);
    ylabel('In view');
    title(sprintf('%s: mean %.1f, minimum %d over %d days', sites{s, 1}, mean(nView{s}), ...
        min(nView{s}), round(days(duration))));
end
xlabel('Time (UTC)');

if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    colors = ["#FF6929" "#139FFF" "#64D413"];
    for j = 1:nPlanes
        k = (j-1)*perPlane + (1:perPlane);
        set(sats(k), MarkerColor=colors(j));
        set([sats(k).Orbit], LineColor=colors(j));
    end
    satelliteScenarioViewer(sc, ShowDetails=false);
end
