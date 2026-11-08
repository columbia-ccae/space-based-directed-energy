% cislunar_trajectory_analysis.m
% Cislunar power beaming from an SBSP satellite in GEO (55 deg inclination) to a
% receiver on the near side of the Moon and to a lunar probe in transit: line of sight
% (blocked by the Earth or the Moon), distances, and received power and power density
% at 10 and 95 GHz over 30 days.
% From the authors' Word document "Cislunar Lunar Trajectory Orbital Analysis Code.docx".
% The probe's initial state and the numerical propagator settings are those of the
% MathWorks example "Model a Lunar Free-Return Trajectory in Satellite Scenario Using
% Numerical Orbit Propagation" (Aerospace Toolbox documentation).
% Power: Friis, P_rx = P_tx*G_tx*G_rx*(lambda/(4*pi*R))^2, with perfect pointing and
% dish gain eta*(pi*D/lambda)^2; power density at the target P_tx*G_tx/(4*pi*R^2).
% The scenario starts at the epoch of the probe's state (17 Nov 2022); the probe is
% evaluated during its free return only. The Moon's position comes from planetEphemeris.
% The relay from the probe to the far side of the Moon is not modelled.
% Revised October 2026: rebuilt from an unfinished draft.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2024a or later (numerical orbit propagation) with the Satellite
%   Communications Toolbox and Aerospace Toolbox; before R2026b, planetEphemeris also needs
%   the ephemeris data (run aeroDataPackage once). Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures and a console summary; 3-D viewer in a desktop session.

% Power beaming parameters (book, Section 10.8)
P_tx  = 12e3;            % transmitted RF power [W]
D_tx  = 3;               % SBSP transmit dish diameter [m]
D_rx  = 3;               % receive dish diameter on the Moon and on the probe [m]
eta   = 0.60;            % aperture efficiency (the draft's value; 0.76 for a good dish)
freqs = [10e9, 95e9];    % power beaming frequencies [Hz]
R_E = 6378.137e3;        % Earth equatorial radius [m]
R_M = 1737.4e3;          % Moon mean radius [m]
c = 299792458;           % speed of light [m/s]

startTime = datetime(2022,11,17,14,40,0);   % epoch of the probe's state (MathWorks example)
stopTime = startTime + days(30);   % about one lunar month (synodic month 29.5 days)
probeEnd = datetime(2022,11,24,12,45,0);    % end of the free-return transit (back at Earth)
sampleTime = 60;                   % seconds
sc = satelliteScenario(startTime,stopTime,sampleTime);

% SBSP satellite in GEO (36,000 km altitude), 55 deg inclination
sat1 = satellite(sc, 42378e3, 0, 55, 0, 0, 0, Name="SBS Sat1");

% Lunar probe: initial state of the MathWorks free-return example, numerically
% propagated with third-body gravity
numericalPropagator(sc, ...
    ODESet=odeset(RelTol=1e-8,AbsTol=1e-8,MaxStep=300), ...
    IncludeThirdBodyGravity=true, ...
    ThirdBodyGravitySource=["Sun" "Mercury" "Venus" "Moon" "Mars" "Jupiter" "Saturn" "Uranus" "Neptune" "Pluto"], ...
    GravitationalPotentialModel="point-mass");
initialPosition = [5927630.386747557; 3087663.891097251; 1174446.969646237];   % m (ICRF)
initialVelocity = [-5190.330300215130; 8212.486957313564; 4605.538019512981];  % m/s
[a, e, i, raan, argp, nu] = ijk2keplerian(initialPosition, initialVelocity);
sat2 = satellite(sc, a, e, i, raan, argp, nu, OrbitPropagator="numerical", Name="SBS Rx Probe");

if usejava('desktop')   % 3-D viewer: needs a desktop MATLAB session
    satelliteScenarioViewer(sc);
end

% Positions over time (GCRF, aligned with ICRF) [m]
[r1, ~, t] = states(sat1);        % 3 x N
r2 = states(sat2);
utc = t(:);
utc.TimeZone = '';               % all times are UTC
leapSeconds = 37;    % s (TAI - UTC)
ttMinusTAI = 32.184; % s
tt = utc + seconds(leapSeconds + ttMinusTAI);
tdbJD = tdbjuliandate([tt.Year tt.Month tt.Day tt.Hour tt.Minute tt.Second]);
rMoon = 1e3 * planetEphemeris(tdbJD, "earth", "moon").';   % 3 x N [m]

% Line of sight: blocked if the segment passes inside the Earth or the Moon
los = @(a, b, centre, radius) seg_dist(a, b, centre) > radius;
toMoon  = vecnorm(rMoon - r1);                                % to the Moon's centre [m]
R_moon  = toMoon - R_M;                                       % to the near-side surface [m]
losMoon = los(r1, rMoon, zeros(3,1), R_E);
inTransit = utc.' <= probeEnd;                                % free-return transit only
toProbe = vecnorm(r2 - r1);                                   % [m]
toProbe(~inTransit) = NaN;
losProbe = los(r1, r2, zeros(3,1), R_E) & los(r1, r2, rMoon, R_M) & inTransit;

% Received power and power density at both frequencies
fprintf('SBSP satellite (GEO, 55 deg) to the Moon over %d days:\n', round(days(stopTime - startTime)));
fprintf('  distance to the near-side surface %.0f - %.0f km; Moon in line of sight %.1f %% of the time\n', ...
    min(R_moon)/1e3, max(R_moon)/1e3, 100*mean(losMoon));
fprintf('SBSP satellite to the probe during its %.1f-day free return: %.0f - %.0f km; in line of sight %.1f %% of the transit\n', ...
    days(probeEnd - startTime), min(toProbe)/1e3, max(toProbe)/1e3, 100*nnz(losProbe)/nnz(inTransit));
fprintf('  closest approach of the probe to the Moon: %.0f km from its centre\n', min(vecnorm(r2(:,inTransit) - rMoon(:,inTransit)))/1e3);
P_moon = zeros(numel(freqs), numel(utc)); P_probe = P_moon;
for k = 1:numel(freqs)
    lambda = c/freqs(k);
    G = @(D) eta*(pi*D/lambda)^2;                             % dish gain (linear)
    S_moon = P_tx*G(D_tx) ./ (4*pi*R_moon.^2);                % power density [W/m^2]
    P_moon(k,:) = P_tx*G(D_tx)*G(D_rx) * (lambda./(4*pi*R_moon)).^2;
    P_probe(k,:) = P_tx*G(D_tx)*G(D_rx) * (lambda./(4*pi*toProbe)).^2;
    P_moon(k,~losMoon) = NaN; P_probe(k,~losProbe) = NaN;
    fprintf('  %4.0f GHz: dish gain %.1f dBi; at the Moon %.2g - %.2g W/m^2 (%.2g - %.2g mW/cm^2), %.2g - %.2g W into a %g m dish\n', ...
        freqs(k)/1e9, 10*log10(G(D_tx)), min(S_moon), max(S_moon), 0.1*min(S_moon), 0.1*max(S_moon), ...
        min(P_moon(k,:)), max(P_moon(k,:)), D_rx);
    fprintf('            probe: %.2g - %.2g W into a %g m dish\n', min(P_probe(k,:)), max(P_probe(k,:)), D_rx);
end

% Plots
figure('Name','Cislunar distances');
plot(utc, R_moon/1e3, 'LineWidth', 1.5); hold on;
plot(utc, toProbe/1e3, 'LineWidth', 1.5);
xlabel('Time'); ylabel('Distance from the SBSP satellite [km]');
legend('Moon (near-side surface)', 'Lunar probe', 'Location', 'best'); grid on;
title('Power beaming distances from GEO');

figure('Name','Cislunar received power');
semilogy(utc, P_moon, 'LineWidth', 1.5); hold on;
semilogy(utc, P_probe, '--', 'LineWidth', 1.5);
xlabel('Time'); ylabel(sprintf('Received power [W] (%g m dishes, %.0f kW)', D_rx, P_tx/1e3));
legend('Moon, 10 GHz', 'Moon, 95 GHz', 'Probe, 10 GHz', 'Probe, 95 GHz', 'Location', 'best'); grid on;
title('Power received from the SBSP satellite (line of sight only)');

if usejava('desktop')
    play(sc);
end

function d = seg_dist(a, b, p)
% Distance from point p to the segments a(:,k)-b(:,k) (3 x N each)
    ab = b - a;
    s = max(0, min(1, sum((p - a).*ab, 1) ./ sum(ab.^2, 1)));
    d = vecnorm(a + s.*ab - p);
end
