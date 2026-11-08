% ground_control_network.m
% Compute how many ground control stations are required to command a single
% satellite in a specified orbit, and visualize ground coverage and ground track.
%
% Capabilities:
%  - User-defined classical orbital elements (a, e, i, RAAN, argPerigee, M0)
%  - Two-body propagation with optional simple J2 secular RAAN/omega rates
%  - Elevation mask and Earth rotation; station and sub-satellite coordinates on the WGS-84
%    ellipsoid (geodetic latitude, local vertical along the ellipsoid normal), as in the book
%  - Candidate ground-station pool (grid points on land); greedy selection to meet coverage metrics
%    (a small station set, not necessarily the minimum)
%  - Visualizations: world map, ground track, selected stations, instantaneous footprint
%
% Default initial conditions (MEO example):
%   altitude = 10,000 km; inclination = 55 deg; e = 1e-4; RAAN = 0; argPerigee = 0; M0 = 0.
%
% References:
% [1] Vallado, Fundamentals of Astrodynamics and Applications, 4th ed., 2013.
% [2] Curtis, Orbital Mechanics for Engineering Students, 4th ed., 2020.
% [3] Montenbruck & Gill, Satellite Orbits, 2000 (ECI/ECEF, sidereal time).
% [4] Kaplan, Modern Spacecraft Dynamics and Control, Wiley, 1976.
% [5] Map background: Mapping Toolbox land areas or coastlines; without the toolbox, the 0 m
%     contour of MATLAB's topo.mat.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 8.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later; Mapping Toolbox optional (land areas on the map).
%   Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 3 figures and a console summary.

clear; clc; close all;

%% 1) Constants
Re  = 6378.137e3;               % Earth equatorial radius [m], WGS-84
mu  = 3.986004418e14;           % Earth GM [m^3/s^2]
omegaE = 7.2921150e-5;          % Earth rotation rate [rad/s]
deg = pi/180;

%% 2) User-defined orbit (classical elements) at epoch t0
% Semi-major axis from altitude:
h_alt   = 10000e3;              % altitude [m]
a       = Re + h_alt;           % semi-major axis [m] (for near-circular)
e       = 1.0e-4;               % eccentricity [-]
i       = 55*deg;               % inclination [rad]
RAAN    = 0*deg;                % Right Ascension of Ascending Node [rad]
argPer  = 0*deg;                % Argument of perigee [rad]
M0      = 0*deg;                % Mean anomaly at epoch [rad]
t0      = 0;                    % epoch [s]

% Optional: simple J2 secular drift (set to true to include)
useJ2Secular = true;
J2   = 1.08262668e-3;
% Mean motion:
n_mean = sqrt(mu/a^3);          % [rad/s]
% J2 secular rates (average, near-circular) [rad/s]:
p = a*(1-e^2);
Omega_dot_J2 = -1.5*n_mean*J2*(Re^2/p^2)*cos(i);
omega_dot_J2 =  0.75*n_mean*J2*(Re^2/p^2)*(5*cos(i)^2 - 1);

%% 3) Simulation timeline
simDays   = 2;                  % simulate N days
dt        = 30;                 % time step [s]
t_vec     = (0:dt:simDays*86400).';
Nt        = numel(t_vec);

%% 4) Visibility settings
elMaskDeg     = 10;             % elevation mask [deg]
elMask        = elMaskDeg*deg;  % [rad]
minAvail      = 0.95;           % required availability (fraction of time visible to at least one station)
maxOutage_s   = 900;            % maximum allowed outage (gap) [s]
maxStations   = 12;             % cap the number of stations for greedy search

%% 5) Candidate ground-station pool (grid points on land)
% Regular grid of candidate sites, kept only where they lie on land: elevation
% above sea level in MATLAB's 1-degree topo.mat (base MATLAB, no toolbox).
lat_grid = (-60:10:60);         % degrees
lon_grid = (0:10:350);          % degrees
[Lon, Lat] = meshgrid(lon_grid, lat_grid);
T = load('topo', 'topo');       % 180 x 360 elevation [m]; row 1 = 89.5 S, column 1 = 0.5 E
row = min(floor(Lat(:) + 90) + 1, 180);
col = mod(floor(Lon(:)), 360) + 1;
onLand = T.topo(sub2ind(size(T.topo), row, col)) > 0;
cand_lats = Lat(onLand);        % degrees
cand_lons = Lon(onLand);        % degrees
Ncand = numel(cand_lats);
fprintf('%d candidate sites on land (of %d grid points)\n', Ncand, numel(Lat));

% Precompute station ECEF vectors as function of Earth rotation at epoch (we'll rotate by sidereal angle over time)
% We treat stations fixed in Earth-fixed frame; we will rotate satellite ECI->ECEF to compute LOS.
sta_lat_rad = cand_lats*deg;
sta_lon_rad = cand_lons*deg;
[sta_x, sta_y, sta_z] = geodetic2ecef_wgs84(sta_lat_rad, sta_lon_rad);
staECEF = [sta_x, sta_y, sta_z];   % [m]

%% 6) Propagate orbit and compute ground track
% Allocate arrays
rECI   = zeros(Nt,3);    % satellite ECI position [m]
rECEF  = zeros(Nt,3);    % satellite ECEF position [m]
subLat = zeros(Nt,1);    % sub-satellite latitude [rad]
subLon = zeros(Nt,1);    % sub-satellite longitude [rad]

for k=1:Nt
    t = t_vec(k);
    % Secularly update RAAN and argPer if enabled
    if useJ2Secular
        Omega_t = RAAN  + Omega_dot_J2*(t - t0);
        omega_t = argPer+ omega_dot_J2*(t - t0);
    else
        Omega_t = RAAN;
        omega_t = argPer;
    end
    M_t = M0 + n_mean*(t - t0);      % mean anomaly at time t
    % Solve Kepler's equation for E
    E_t = solveKeplerE(M_t, e);
    % Position in perifocal frame
    rPQW = [a*(cos(E_t)-e);
            a*sqrt(1-e^2)*sin(E_t);
            0];
    % Rotation to ECI: R3(RAAN) * R1(i) * R3(omega)
    rECI(k,:) = (R3(Omega_t)*R1(i)*R3(omega_t))*rPQW;
    % ECI -> ECEF via simple Earth rotation
    theta_g = omegaE*t;             % Greenwich angle at t (simplified; t0=0 => theta0=0)
    rECEF(k,:) = (R3(-theta_g))*rECI(k,:).';
    % Sub-satellite lat/lon from ECEF
    [latK, lonK] = ecef2latlon_wgs84(rECEF(k,:));
    subLat(k) = latK; subLon(k) = lonK;
end

%% 7) Compute visibility (elevation) to candidate stations over time
% Visibility matrix: time x station -> logical visibility above mask
% (vectorised over time; same formula as elevationFromECEF)
vis = false(Nt, Ncand);
elDeg = zeros(Nt, Ncand);  % elevation in deg (optional)
for s=1:Ncand
    rg = staECEF(s,:);                          % station ECEF
    up = [cos(sta_lat_rad(s))*cos(sta_lon_rad(s)), cos(sta_lat_rad(s))*sin(sta_lon_rad(s)), sin(sta_lat_rad(s))];   % ellipsoid normal (local vertical)
    rho = rECEF - rg;                           % topocentric vectors [Nt x 3]
    sinEl = (rho * up.') ./ sqrt(sum(rho.^2, 2));
    el = asin(max(-1, min(1, sinEl)));
    elDeg(:,s) = el/deg;
    vis(:,s) = (el >= elMask);
end
% Overall availability at each time step (any station sees satellite)
visAny = any(vis, 2);
avail  = mean(visAny);
% Maximum outage (max consecutive false) in seconds
maxOutage = longestFalseRun(visAny)*dt;

fprintf('Initial candidate pool: availability = %.2f%%, max outage = %.0f s with %d stations\n', ...
    100*avail, maxOutage, Ncand);

%% 8) Greedy selection of a station set that meets the coverage targets
% (adds the station with the largest marginal gain at each step; the result
% is small but not guaranteed to be the minimum)
selected = false(1, Ncand);
covered  = false(Nt,1);
iters = 0;
while ( (mean(covered) < minAvail || longestFalseRun(covered) * dt > maxOutage_s) && iters < maxStations )
    % Compute marginal gain for each unused station
    gains = zeros(1, Ncand);
    for s=1:Ncand
        if ~selected(s)
            newCovered = covered | vis(:,s);
            % Composite metric: weight availability gain and outage reduction
            gainAvail = mean(newCovered) - mean(covered);
            gapCurrent = longestFalseRun(covered)*dt;
            gapNew     = longestFalseRun(newCovered)*dt;
            gainGap    = max(0, (gapCurrent - gapNew)/max(maxOutage_s,1));
            % Weighted gain (tune weights if desired)
            gains(s) = gainAvail + 0.2*gainGap;
        else
            gains(s) = -Inf;
        end
    end
    % Pick the station with maximum gain
    [gmax, sIdx] = max(gains);
    if ~isfinite(gmax)
        break;
    end
    selected(sIdx) = true;
    covered = covered | vis(:,sIdx);
    iters = iters + 1;
    fprintf('Add station %d at (lat=%.1f, lon=%.1f): availability now %.2f%%, max outage %.0f s\n', ...
        sIdx, cand_lats(sIdx), cand_lons(sIdx), 100*mean(covered), longestFalseRun(covered)*dt);
end

selIdx = find(selected);
fprintf('\nSelected %d stations (greedy; targets met or station cap reached):\n', numel(selIdx));
for k=1:numel(selIdx)
    s = selIdx(k);
    fprintf('  #%02d: lat = %+6.2f deg, lon = %+7.2f deg\n', s, cand_lats(s), cand_lons(s));
end
fprintf('Final availability = %.2f%%, max outage = %.0f s\n', 100*mean(covered), longestFalseRun(covered)*dt);

%% 9) Visualizations

% 9a) World map with ground track, selected stations, and instantaneous footprint
figure('Name','Ground Track and Stations'); hold on; grid on;
hMap = gobjects(0); mapLabels = {};
landDrawn = false;
% Option 1: Mapping Toolbox available -> filled land areas
if license('test', 'map_toolbox')
    try
        land = shaperead('landareas', 'UseGeoCoords', true);
        hLand = geoshow([land.Lat], [land.Lon], 'DisplayType', 'polygon', ...
            'FaceColor', [0.95 0.95 0.95], 'EdgeColor', [0.5 0.5 0.5]);
        hMap(end+1) = hLand(1); mapLabels{end+1} = 'Land';
        landDrawn = true;
    catch
        % fall through to coastlines
    end
end
% Option 2: coastline outline
if ~landDrawn
    try
        % Mapping Toolbox data: coastlines struct
        load coastlines
        hMap(end+1) = plot(coastlon, coastlat, 'k-'); mapLabels{end+1} = 'Coastline';
    catch
        % Base MATLAB: the 0 m contour of topo.mat (1-degree elevation grid, row 1 south)
        topoData = load('topo.mat', 'topo');
        Ztopo = [topoData.topo(:,181:360) topoData.topo(:,1:180)];   % longitudes -180..180
        [~, hCoast] = contour(-179.5:179.5, -89.5:89.5, Ztopo, [0 0], 'k-');
        hMap(end+1) = hCoast; mapLabels{end+1} = 'Coastline';
    end
end

% Plot ground track for the first day (to reduce clutter)
idxDay = t_vec <= 86400;
trackLon = subLon(idxDay)/deg; trackLat = subLat(idxDay)/deg;
jump = [false; abs(diff(trackLon)) > 180];    % break the line where it wraps at +/-180 deg
trackLon(jump) = NaN; trackLat(jump) = NaN;
hMap(end+1) = plot(trackLon, trackLat, 'b-', 'LineWidth', 1.2); mapLabels{end+1} = 'Ground track';

% Plot selected ground stations
% (candidate longitudes are 0..350 deg east; wrap to -180..180 for the map)
hMap(end+1) = scatter(mod(cand_lons(selIdx)+180, 360)-180, cand_lats(selIdx), 60, 'r', 'filled', 'MarkerEdgeColor','k');
mapLabels{end+1} = 'Selected GS';

xlabel('Longitude [deg]'); ylabel('Latitude [deg]');
title(sprintf('Ground Track and Selected Stations (elevation mask %d deg)', elMaskDeg));
axis equal
xlim([-180 180]); ylim([-90 90]);   % set after axis equal so the limits are kept

% Instantaneous coverage footprint at a chosen epoch
t_plot = 2*3600;  % 2 hours into simulation
[~, kplot] = min(abs(t_vec - t_plot));
rs_now = rECEF(kplot,:);
% Build a quick coverage mask by sampling a lat/lon grid and testing elevation
[gridLon, gridLat] = meshgrid(-180:2:180, -80:2:80);
G = false(size(gridLat));
for ii=1:numel(gridLat)
    latp = gridLat(ii)*deg; lonp = gridLon(ii)*deg;
    [gx, gy, gz] = geodetic2ecef_wgs84(latp, lonp);
    elp = elevationFromECEF(rs_now, [gx, gy, gz]);
    G(ii) = (elp >= elMask);
end
% Overlay coverage points (semi-transparent)
maskLon = gridLon(G); maskLat = gridLat(G);
hMap(end+1) = scatter(maskLon, maskLat, 8, [0.2 0.7 0.2], 'filled', 'MarkerFaceAlpha', 0.2, 'MarkerEdgeAlpha',0.2);
mapLabels{end+1} = 'Instantaneous coverage';

legend(hMap, mapLabels, 'Location','southoutside');

% 9b) Coverage timeline (which station covers when)
figure('Name','Coverage Timeline'); 
imagesc(t_vec/3600, 1:numel(selIdx), vis(:,selIdx).'); colormap([1 1 1; 0.2 0.6 1]);
caxis([0 1]); colorbar('Ticks',[0,1],'TickLabels',{'No','Yes'});
xlabel('Time [hours]'); ylabel('Selected Station Index');
title('Per-station visibility (above elevation mask)');

% 9c) Any-station availability timeline
figure('Name','Any-station availability');
stairs(t_vec/3600, covered, 'g', 'LineWidth',1.5); grid on;
ylim([-0.1 1.1]); xlabel('Time [hours]'); ylabel('Visible (any station)');
title(sprintf('Availability: %.1f%%, Max outage: %.0f s', 100*mean(covered), longestFalseRun(covered)*dt));

%% 10) Notes / Next Steps
% - Replace the station candidate pool with actual site coordinates.
% - Tune the greedy selection weights or add constraints (e.g., hemispheric diversity).
% - Increase propagation fidelity (SGP4, IAU-2006 precession/nutation) for operations.
% - Include link budget masks (rain zones, frequency restrictions) to refine "usable" passes.
% - Extend to multi-satellite constellations by OR-ing visibilities across satellites.

%% ===================== Helper Functions =====================

function E = solveKeplerE(M, e)
% Solve Kepler's equation: M = E - e sin E, for eccentric anomaly E.
    Mwrap = atan2(sin(M), cos(M)); % wrap to [-pi, pi]
    E = Mwrap;                     % initial guess
    for it=1:15
        f = E - e*sin(E) - Mwrap;
        fp= 1 - e*cos(E);
        dE = -f/fp;
        E = E + dE;
        if abs(dE) < 1e-12, break; end
    end
end

function R = R1(phi)
% Rotation about x-axis by angle phi
    c = cos(phi); s = sin(phi);
    R = [1 0 0; 0 c -s; 0 s c];
end

function R = R3(phi)
% Rotation about z-axis by angle phi
    c = cos(phi); s = sin(phi);
    R = [c -s 0; s c 0; 0 0 1];
end

function [x, y, z] = geodetic2ecef_wgs84(lat, lon)
% Convert geodetic lat/lon on the WGS-84 ellipsoid (height 0) to ECEF [m]
% lat, lon in radians.
    a = 6378137.0; f = 1/298.257223563; e2 = f*(2 - f);
    N = a ./ sqrt(1 - e2*sin(lat).^2);          % prime-vertical radius of curvature
    x = N .* cos(lat) .* cos(lon);
    y = N .* cos(lat) .* sin(lon);
    z = N .* (1 - e2) .* sin(lat);
end

function [lat, lon] = ecef2latlon_wgs84(rECEF)
% Convert an ECEF vector [m] to WGS-84 geodetic lat/lon [rad] (iterative)
    a = 6378137.0; f = 1/298.257223563; e2 = f*(2 - f);
    x = rECEF(1); y = rECEF(2); z = rECEF(3);
    lon = atan2(y, x);
    p = sqrt(x^2 + y^2);
    lat = atan2(z, p*(1 - e2));
    for it = 1:10
        N = a / sqrt(1 - e2*sin(lat)^2);
        h = p/cos(lat) - N;
        lat = atan2(z, p*(1 - e2*N/(N + h)));
    end
end

function el = elevationFromECEF(rsECEF, rgECEF)
% Compute elevation angle (radians) from ground station at rgECEF to satellite at rsECEF.
% Steps:
%  - Local ENU frame at ground: build east, north, up unit vectors from station lat/lon.
%  - Topocentric vector: rho = rs - rg.
%  - Elevation = asin( dot(rho_hat, up) ).
    % Ground site lat/lon
    [latg, long] = ecef2latlon_wgs84(rgECEF);
    % Local ENU unit vectors
    slat = sin(latg); clat = cos(latg); slon = sin(long); clon = cos(long);
    u = [clat*clon, clat*slon, slat];           % Up (zenith)
    e = [-slon, clon, 0];                        % East
    n = [-slat*clon, -slat*slon, clat];         % North (not used directly)
    % Topocentric vector
    rho = (rsECEF - rgECEF);
    rho_hat = rho / norm(rho);
    % Elevation
    el = asin( max(-1,min(1, dot(rho_hat, u) )) );
end

function L = longestFalseRun(logicalVec)
% Return the length (in samples) of the longest consecutive run of false in a logical vector.
    if isempty(logicalVec)
        L = 0; return;
    end
    % Invert: false -> 1, true -> 0, then find max consecutive 1's.
    x = ~logicalVec(:);
    if ~any(x), L = 0; return; end
    % Find run lengths
    d = diff([0; x; 0]);
    runStarts = find(d == 1);
    runEnds   = find(d == -1) - 1;
    runLens   = runEnds - runStarts + 1;
    L = max(runLens);
end
