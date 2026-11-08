% sbs_two_satellites_two_ground_stations.m
% Case 3b of Chapter 10 (Figure 13): two SBSP satellites at 10,000 km altitude (30 and
% 60 deg inclination, RAAN 350 and 120 deg) beam power to each other and to two ground
% stations, Columbia University and Kirtland AFB (New Mexico), over one day. When is
% the whole chain Columbia - satellite 1 - satellite 2 - Kirtland in line of sight,
% how does that change with altitude, and how much power arrives over each link
% (Friis, far field, perfect pointing) with the book's transmitter: 12 kW at 10 GHz
% from a 3 m dish (Section 10.8)?
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox and
%   Aerospace Toolbox. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary; 3-D viewer in a desktop session.

startTime = datetime(2025,2,15,20,55,0);   % UTC
stopTime = startTime + days(1);
sampleTime = 60;              % s
R_E = 6378.137e3;             % Earth equatorial radius [m]
alt = 10000e3;                % altitude of both satellites [m] (book: 10,000 km MEO)
orb1 = [0.00469 30 350 0   0];   % satellite 1: e, inclination, RAAN, arg. of perigee, true anomaly [deg]
orb2 = [0       60 120 0 300];   % satellite 2
sites = {'Columbia University', 40.8075, -73.9626
         'Kirtland AFB, NM',    35.0489, -106.5506};
altSweep = [10000 20000 35786]*1e3;   % altitudes for the chain coverage [m]
P_tx = 12e3;                  % transmitted power on every link [W]
D = 3;                        % dish diameter, transmit and receive [m]
f = 10e9;                     % frequency [Hz]
eta = 0.60;                   % aperture efficiency
c = 299792458;                % speed of light [m/s]

% Main scenario
[sc, nodes] = relay_scenario(startTime, stopTime, sampleTime, R_E + alt, orb1, orb2, sites);
chainInView = accessStatus(access(nodes{:}));
fprintf('Relay %s - %s - %s - %s, %s UTC + 1 day\n', nodes{1}.Name, nodes{2}.Name, ...
    nodes{3}.Name, nodes{4}.Name, string(startTime, 'yyyy-MM-dd HH:mm'));
fprintf('  whole chain in line of sight: %.0f min (%.1f %% of the day)\n', ...
    nnz(chainInView)*sampleTime/60, 100*mean(chainInView));

% Power over each link while it is in view (Friis, perfect pointing)
lambda = c/f;
G = eta*(pi*D/lambda)^2;                     % dish gain (linear)
fprintf('  %.0f kW at %g GHz from %g m dishes (gain %.1f dBi):\n', P_tx/1e3, f/1e9, D, 10*log10(G));
figure('Name', 'Relay received power', 'Position', [100 100 900 480]);
names = cell(1, 3);
for h = 1:3
    src = nodes{h}; dst = nodes{h+1};
    [~, ~, R, t] = aer(src, dst);             % range over time [m]
    inView = accessStatus(access(src, dst));
    R(~inView) = NaN;
    P_rx = P_tx*G^2*(lambda./(4*pi*R)).^2;    % received power [W]
    names{h} = sprintf('%s - %s', src.Name, dst.Name);
    fprintf('    %-40s in view %4.1f %%, %6.0f - %6.0f km, received %.2g - %.2g W\n', names{h}, ...
        100*mean(inView), min(R)/1e3, max(R)/1e3, min(P_rx), max(P_rx));
    semilogy(t, P_rx, 'LineWidth', 1.8); hold on;
end
grid on; xlabel('Time (UTC)'); ylabel('Received power (W)');
title(sprintf('Power received over each link (%.0f kW, %g GHz, %g m dishes)', P_tx/1e3, f/1e9, D));
legend(names, 'Location', 'best');

% Chain coverage vs altitude (both satellites at the same altitude)
for a = R_E + altSweep
    [scA, n] = relay_scenario(startTime, stopTime, sampleTime, a, orb1, orb2, sites);   % scA keeps the scenario alive
    fprintf('  both satellites at %5.0f km: whole chain in line of sight %4.1f %% of the day\n', ...
        (a - R_E)/1e3, 100*mean(accessStatus(access(n{:}))));
end

if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    access(nodes{:});
    satelliteScenarioViewer(sc);
    play(sc);
end

function [sc, nodes] = relay_scenario(t0, t1, dt, a, orb1, orb2, sites)
% Scenario with the chain {ground station 1, satellite 1, satellite 2, ground station 2}
    sc = satelliteScenario(t0, t1, dt);
    sat = @(o, name) satellite(sc, a, o(1), o(2), o(3), o(4), o(5), Name=name, ...
        OrbitPropagator="two-body-keplerian");
    nodes = {groundStation(sc, sites{1, 2}, sites{1, 3}, Name=sites{1, 1}), ...
             sat(orb1, "SBSP 1"), sat(orb2, "SBSP 2"), ...
             groundStation(sc, sites{2, 2}, sites{2, 3}, Name=sites{2, 1})};
end
