% space_to_earth_beaming_simplified.m
% Space-to-Earth power beaming, simplified case: two SBSP satellites (2,000 and
% 10,000 km altitude, 55 deg inclination) with fixed, nadir-pointing beam antennas
% (45 deg half-angle) and one receiver site, Columbia University, with a 30 deg
% elevation mask, over one day. For each satellite and for the pair: the share of the
% day in which the site can receive power, and how much of that time the satellite is
% sunlit (collecting energy) and the site is in darkness (needing power).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2023b or later (eclipse analysis) with the Satellite Communications
%   Toolbox and Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary; 3-D viewer in a desktop session.

startTime = datetime(2024,12,12,0,0,0);
stopTime = startTime + days(1);
sampleTime = 60;              % s
R_E = 6378e3;                 % Earth radius used for the altitudes [m]
alt = [2000 10000]*1e3;       % satellite altitudes [m]
ecc = 0.005;                  % eccentricity
inc = 55;                     % inclination [deg]
raan = 90;                    % right ascension of the ascending node [deg]
halfAngle = 45;               % half-angle of the beam antenna cone [deg]
site = {'Columbia University', 40.8075, -73.9626};   % name, latitude, longitude
minEl = 30;                   % elevation mask of the site [deg]

sc = satelliteScenario(startTime, stopTime, sampleTime);
gs = groundStation(sc, site{2}, site{3}, Name=site{1}, MinElevationAngle=minEl);
nSat = numel(alt);
names = strings(1, nSat);
for k = 1:nSat
    sat = satellite(sc, R_E + alt(k), ecc, inc, raan, 0, 0, ...
        Name=sprintf("SBSP %d (%g km)", k, alt(k)/1e3));
    beam = conicalSensor(sat, MaxViewAngle=2*halfAngle);   % fixed, nadir-pointing
    [st, t] = accessStatus(access(beam, gs));   % site in the beam and above its mask
    if k == 1
        inView = false(nSat, numel(t));
        sunlit = inView;
    end
    inView(k, :) = st;
    sunlit(k, :) = ~in_eclipse(eclipse(sat, IncludeLunarEclipse=true), t);
    names(k) = sat.Name;
end
dark = in_eclipse(eclipse(gs), t);   % the site is in Earth's shadow: night
useful = inView & sunlit & dark;

% Durations from the samples: (number of samples) x sampleTime
pct = @(m) 100*nnz(m)/numel(m);
dur = @(m) nnz(m)*sampleTime/60;     % [min]
fprintf('%s, elevation mask %g deg, %s + 1 day (%g s steps); site in darkness %.1f h\n', ...
    site{1}, minEl, string(startTime, 'yyyy-MM-dd'), sampleTime, dur(dark)/60);
fprintf('  %-20s %20s %9s %10s %15s\n', 'satellite', 'site in view', 'sunlit*', 'site dark*', ...
    'sunlit & dark');
for k = 1:nSat
    v = inView(k, :);
    fprintf('  %-20s %6.1f %% (%4.0f min) %7.0f %% %9.0f %% %13.1f %%\n', names(k), pct(v), dur(v), ...
        100*nnz(v & sunlit(k, :))/nnz(v), 100*nnz(v & dark)/nnz(v), pct(useful(k, :)));
end
fprintf('  %-20s %6.1f %% (%4.0f min)%22s %13.1f %%\n', 'either satellite', pct(any(inView, 1)), ...
    dur(any(inView, 1)), '', pct(any(useful, 1)));
fprintf('  * share of the time in view; the other columns are shares of the day\n');

% Timeline: one row per state
figure('Name', 'Space-to-Earth beaming timeline', 'Position', [100 100 900 420]);
rows = dark;
labels = "site in darkness";
colors = [0.3 0.3 0.3];
for k = 1:nSat
    rows = [rows; sunlit(k, :); inView(k, :)]; %#ok<AGROW>
    labels = [labels, names(k) + " sunlit", names(k) + " in view"]; %#ok<AGROW>
    colors = [colors; 0.95 0.65 0.10; 0.00 0.45 0.80]; %#ok<AGROW>
end
hold on;
for r = 1:size(rows, 1)
    y = size(rows, 1) - r + 1;
    v = y*ones(size(t)); v(~rows(r, :)) = NaN;
    plot(t, v, '-', 'Color', colors(r, :), 'LineWidth', 10);
end
yticks(1:size(rows, 1)); yticklabels(flip(labels)); ylim([0.5 size(rows, 1) + 0.5]);
grid on; xlabel('Time (UTC)');
title(sprintf('Beaming to %s (elevation above %g deg, %g deg beam half-angle)', site{1}, minEl, halfAngle));

if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    satelliteScenarioViewer(sc);
    play(sc);
end

function e = in_eclipse(ecl, t)
% True at the times t that fall in an eclipse interval (umbra or penumbra) of ecl
    iv = eclipseIntervals(ecl);
    e = false(size(t));
    for j = 1:height(iv)
        e = e | (t >= iv.StartTime(j) & t <= iv.EndTime(j));
    end
end
