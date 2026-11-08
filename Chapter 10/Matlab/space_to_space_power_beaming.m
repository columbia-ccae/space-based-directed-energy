% space_to_space_power_beaming.m
% Case 3a of Chapter 10 (Figure 12): space-to-space power beaming over one day between
% two SBSP satellites in the same circular orbital plane (55 deg inclination):
% satellite 2 (11,000 km altitude, longer in sunlight) beams to satellite 1
% (1,000 km). When is satellite 1 in line of sight of satellite 2 and within the
% beaming range, how much of each eclipse of satellite 1 can the beam cover, and how
% much power arrives (Friis, far field, perfect pointing) with the book's transmitter:
% 12 kW at 10 GHz from a 3 m dish (Section 10.8)? The book's windows (7.56 h, 31.5 % of
% the day) end where the range exceeds about 15,000 km, the default maximum range;
% line of sight alone gives longer windows (also printed).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2023b or later (eclipse analysis) with the Satellite Communications
%   Toolbox and Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary; 3-D viewer in a desktop session.

startTime = datetime(2020,11,25,0,0,0);   % UTC, the day of the book's Figure 12
stopTime = startTime + days(1);
sampleTime = 60;              % s
R_E = 6378e3;                 % Earth radius used for the altitudes [m]
alt = [1000 11000]*1e3;       % satellite 1 (receiver), satellite 2 (transmitter) [m]
inc = 55;                     % inclination of the common plane [deg]
P_tx = 12e3;                  % transmitted power [W]
D = 3;                        % dish diameter, transmit and receive [m]
f = 10e9;                     % frequency [Hz]
eta = 0.60;                   % aperture efficiency
R_max = 15000e3;              % maximum beaming range [m] (Inf: line of sight only)
c = 299792458;                % speed of light [m/s]

sc = satelliteScenario(startTime, stopTime, sampleTime);
rx = satellite(sc, R_E + alt(1), 0, inc, 0, 0, 0, Name="SBSP 1 (1,000 km)");
tx = satellite(sc, R_E + alt(2), 0, inc, 0, 0, 0, Name="SBSP 2 (11,000 km)");
[inView, t] = accessStatus(access(tx, rx));   % line of sight, not blocked by the Earth
[~, ~, R] = aer(tx, rx);      % range [m]
R(~inView) = NaN;
lambda = c/f;
G = eta*(pi*D/lambda)^2;      % dish gain (linear)
P_rx = P_tx*G^2*(lambda./(4*pi*R)).^2;   % received power [W]
losWin = windows(inView, t);
win = windows(inView & R <= R_max, t);  % beaming windows: in line of sight and range

day = seconds(stopTime - startTime);
fprintf('%s beams to %s, %s (1 day)\n', tx.Name, rx.Name, string(startTime, 'yyyy-MM-dd'));
fprintf('  line of sight: %2d windows, %5.2f h (%.1f %% of the day), range %.0f - %.0f km\n', ...
    height(losWin), sum(losWin.Duration)/3600, 100*sum(losWin.Duration)/day, min(R)/1e3, max(R)/1e3);
fprintf('  within %.0f km: %2d windows, %5.2f h (%.1f %% of the day)\n', R_max/1e3, ...
    height(win), sum(win.Duration)/3600, 100*sum(win.Duration)/day);
fprintf('  %.0f kW at %g GHz from %g m dishes (gain %.1f dBi): received %.2g W at %.0f km, %.2g W at the shortest range\n', ...
    P_tx/1e3, f/1e9, D, 10*log10(G), P_tx*G^2*(lambda/(4*pi*min(R_max, max(R))))^2, ...
    min(R_max, max(R))/1e3, max(P_rx));

% Eclipses of satellite 1 and the part of each that the beam covers
ecl = eclipseIntervals(eclipse(rx));
fprintf('  Eclipses of %s (UTC) and beam coverage:\n', rx.Name);
for k = 1:height(ecl)
    e0 = ecl.StartTime(k); e1 = ecl.EndTime(k);
    b0 = max(e0, win.StartTime); b1 = min(e1, win.EndTime);   % overlap with each window
    on = b1 > b0;
    covered = sum(seconds(b1(on) - b0(on)));
    if any(on)
        beam = sprintf('beam %s - %s', string(min(win.StartTime(on)), 'HH:mm'), string(max(win.EndTime(on)), 'HH:mm'));
    else
        beam = 'no beam      ';
    end
    fprintf('    %s - %s (%2.0f min): %s, %5.1f %% of the eclipse\n', string(e0, 'HH:mm'), ...
        string(e1, 'HH:mm'), minutes(e1 - e0), beam, 100*covered/seconds(e1 - e0));
end

figure('Name', 'Space-to-space beaming', 'Position', [100 100 900 420]);
h = semilogy(t, P_rx, 'LineWidth', 1.8);
hold on;
for k = 1:height(ecl)
    xregion(ecl.StartTime(k), ecl.EndTime(k), FaceColor=[0.6 0.6 0.6]);
end
if isfinite(R_max)
    hLim = yline(P_tx*G^2*(lambda/(4*pi*R_max))^2, '--', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.2);
    legend([h hLim], 'received power', sprintf('at the %.0f km range limit', R_max/1e3), ...
        'Location', 'southoutside', 'Orientation', 'horizontal', 'AutoUpdate', 'off');
end
grid on; xlabel('Time (UTC)'); ylabel('Received power (W)');
title(sprintf('Power received by %s in line of sight (grey: its eclipses)', rx.Name));

if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    satelliteScenarioViewer(sc);
    play(sc);
end

function w = windows(mask, t)
% Start and end times of the runs of true samples in mask, with their durations
% (end minus start, as accessIntervals counts them)
    d = diff([false, mask(:)', false]);   % +1 at the first sample of a run, -1 after its last
    w = table(t(d(1:end-1) == 1)', t(d(2:end) == -1)', 'VariableNames', {'StartTime', 'EndTime'});
    w.Duration = seconds(w.EndTime - w.StartTime);
end
