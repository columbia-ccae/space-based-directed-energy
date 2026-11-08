% sbsp_srp_drift.m
% Propagate Earth satellite with Solar Radiation Pressure (SRP) to estimate
% solar-induced orbital drift as function of PV array area.
%
% Both orbits (with and without SRP) start with the same MEAN semi-major
% axis, as a satellite placed in its slot would. (Starting both from the
% same osculating state instead gives the SRP orbit a different mean
% semi-major axis and an along-track drift that depends only on where the
% satellite starts relative to the Sun.) For a Sun-tracking array the main
% SRP effect is then a growth of the eccentricity, which appears as a daily
% along-track oscillation (libration) of amplitude about 2*a*e.
% As in the book (Chapter 8, Section 8.4.1, Figure 10): 30-day run, and SRP is switched off
% in Earth's umbra (cylindrical shadow test, no penumbra), as the book describes.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 8.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures and a console summary; with write_csv = true also two CSV files for
%   one array area (along-track offset and SRP acceleration; weekly station-keeping
%   delta-v), sbsp_alongtrack_GEO_A2000_mass4000.csv and sbsp_weekly_dv_GEO.csv by default.
clear; close all; clc;

%% User parameters (edit)
mu = 398600.4418e9;        % Earth's mu [m^3/s^2]
AU = 1.495978707e11;       % Astronomical Unit [m]
P0 = 4.56e-6;              % Solar radiation pressure at 1 AU [N/m^2]
Cr = 1.3;                  % Coefficient of reflectivity (typical 1.2-1.5)
mass = 4000;               % Satellite mass [kg] (example large SBSP platform)
areas = [100, 500, 2000, 10000]; % PV array areas [m^2] to test
sun_tracking = true;       % true: array normal points to Sun; false: fixed body normal
panel_normal_body = [1;0;0]; % if not sun-tracking, panel normal in body coords (unit)
sim_days = 30;             % simulation duration [days] (the book's Figure 10)
dt_out = 3600;             % output interval for results [s]
obliquity_deg = 23.44;     % tilt of the Sun's path to the equator [deg] (0: Sun in the orbit plane)
trim_mean_a = true;        % start the SRP orbit with the reference orbit's mean semi-major axis
write_csv = false;         % true: also write the two CSV files (see the end of the script)
csv_area = 2000;           % array area for the CSV files [m^2]
csv_days = 30;             % duration of the CSV run [days]
csv_dt = 600;              % output step of the CSV run [s]

% Choose orbit: 'GEO' or 'MEO'
orbitType = 'GEO'; % 'GEO' or 'MEO'

%% Setup initial orbit (circular)
switch orbitType
    case 'GEO'
        alt = 35786e3; % GEO altitude above Earth's surface [m]
    case 'MEO'
        alt = 20200e3; % typical MEO (e.g., GPS) altitude [m]
    otherwise
        error('Unknown orbit type');
end
Re = 6378.137e3;      % Earth's equatorial radius [m]
a0 = Re + alt;        % initial semi-major axis [m]
inc = deg2rad(0);     % equatorial for simplicity
% initial position in ECI: start at x = a (towards the Sun at t = 0, the
% March equinox), velocity = circular speed
r0 = [a0; 0; 0];
v0 = [0; sqrt(mu/a0); 0];
T_orbit = 2*pi*sqrt(a0^3/mu);

% time array
t0 = 0;
tf = sim_days*86400;
tspan = t0:dt_out:tf;
% plus 720 uniform samples over the last full orbit, for exact one-orbit averages
t_avg = tf - T_orbit + (0:719)*T_orbit/720;
tspan = unique([tspan, t_avg]);

% Sun angular rate (radians per second) about ecliptic (simple model)
omega_sun = 2*pi / (365.25*86400);
eps_obl = deg2rad(obliquity_deg);

%% Baseline (no SRP) propagation for drift reference
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[~, y_noSRP] = ode45(@(t,y) twoBody(t,y,mu), tspan, [r0; v0], opts);
u_ref = atan2(y_noSRP(:,2), y_noSRP(:,1));      % in-plane angle of the reference

%% Propagate for each area and compute drift relative to noSRP
results = struct();
[~, last_orbit] = ismember(t_avg, tspan);   % indices of the samples over the last orbit
figure('Name','Along-track drift vs time','NumberTitle','off'); hold on;
for i = 1:numel(areas)
    A = areas(i);
    rhs = @(t,y) twoBody_plus_SRP(t,y,mu,P0,Cr,A,mass,AU,omega_sun,eps_obl,sun_tracking,panel_normal_body);
    % Trim the initial speed so that the mean semi-major axis over the
    % first orbit equals a0 (SRP adds a once-per-orbit term to a).
    v_start = start_velocity(rhs, r0, a0, mu, T_orbit, opts, trim_mean_a);
    % propagate including SRP model
    [~, y_srp] = ode45(rhs, tspan, [r0; v_start], opts);
    % along-track offset: difference of the in-plane angles times a0
    u_srp = atan2(y_srp(:,2), y_srp(:,1));
    along_track = a0 * angle(exp(1i*(u_srp - u_ref)));   % [m]
    e_t = osc_ecc(y_srp, mu);                             % osculating eccentricity
    plot(tspan/86400, along_track/1e3, 'LineWidth',1.0);
    results(i).area = A;
    results(i).t = tspan;
    results(i).along_track_km = along_track/1e3;
    results(i).e = e_t;
    % element changes at the end (the reference orbit stays circular)
    results(i).delta_e = e_t(end);
    results(i).libration_km = (max(along_track(last_orbit)) - min(along_track(last_orbit)))/2/1e3;
    results(i).mean_drift_km = mean(along_track(last_orbit))/1e3;
    results(i).delta_a_mean = mean(osc_sma(y_srp(last_orbit,:), mu) - osc_sma(y_noSRP(last_orbit,:), mu));
    h_end = cross(y_srp(end,1:3), y_srp(end,4:6));
    results(i).delta_inc = rad2deg(acos(h_end(3)/norm(h_end))) - rad2deg(inc);
end
legend(arrayfun(@(x) sprintf('A=%.0f m^2',x), areas, 'UniformOutput',false),'Location','best');
xlabel('Time [days]'); ylabel('Along-track offset [km]');
title('Along-track offset from the reference orbit (daily libration)');
grid on;

figure('Name','Eccentricity vs time','NumberTitle','off'); hold on;
for i = 1:numel(results)
    plot(tspan/86400, results(i).e, 'LineWidth',1.5);
end
legend(arrayfun(@(x) sprintf('A=%.0f m^2',x), areas, 'UniformOutput',false),'Location','best');
xlabel('Time [days]'); ylabel('Eccentricity [-]');
title('Eccentricity growth due to SRP'); grid on;

%% Print summary table
fprintf('Summary after %.1f days (%s, %.0f kg, Cr = %.1f):\n', sim_days, orbitType, mass, Cr);
fprintf('Area[m^2]  A/m[m^2/kg]  Delta_e     2*a*e [km]  libration [km]  mean drift [km]  mean Delta_a [m]  Delta_inc [deg]\n');
for i=1:numel(results)
    fprintf('%8d   %9.3f   %9.3e   %9.1f   %11.1f   %13.1f   %14.2f   %12.2e\n', results(i).area, ...
        results(i).area/mass, results(i).delta_e, 2*a0*results(i).delta_e/1e3, results(i).libration_km, ...
        results(i).mean_drift_km, results(i).delta_a_mean, results(i).delta_inc);
end
fprintf('(libration, mean drift and mean Delta_a: over the last orbit)\n');

%% Optional: CSV files for one array area
% Along-track offset and along-track SRP acceleration at csv_dt steps, and the
% weekly station-keeping delta-v: tangential burns that cancel each week's change
% of the eccentricity vector cost (v/2)*|de|.
if write_csv
    A = csv_area;
    rhs = @(t,y) twoBody_plus_SRP(t,y,mu,P0,Cr,A,mass,AU,omega_sun,eps_obl,sun_tracking,panel_normal_body);
    v_start = start_velocity(rhs, r0, a0, mu, T_orbit, opts, trim_mean_a);
    t_csv = (0:csv_dt:csv_days*86400).';
    [~, y_ref] = ode45(@(t,y) twoBody(t,y,mu), t_csv, [r0; v0], opts);
    [~, y_csv] = ode45(rhs, t_csv, [r0; v_start], opts);
    along_km = a0 * angle(exp(1i*(atan2(y_csv(:,2), y_csv(:,1)) - atan2(y_ref(:,2), y_ref(:,1))))) / 1e3;
    a_t = zeros(numel(t_csv), 1);                     % along-track SRP acceleration [m/s^2]
    for k = 1:numel(t_csv)
        v_k = y_csv(k,4:6).';
        a_t(k) = dot(srp_accel(t_csv(k), y_csv(k,1:3).', P0, Cr, A, mass, AU, omega_sun, eps_obl, ...
            sun_tracking, panel_normal_body), v_k/norm(v_k));
    end
    f1 = sprintf('sbsp_alongtrack_%s_A%d_mass%d.csv', orbitType, A, mass);
    writetable(table(t_csv/86400, along_km, a_t, 'VariableNames', {'time_days','along_track_km','a_t_mps2'}), f1);
    ev = osc_ecc_vec(y_csv, mu);
    edges = unique([0:7:csv_days, csv_days]);         % week boundaries [days]
    idx = round(edges*86400/csv_dt) + 1;
    weekly_dv = sqrt(mu/a0)/2 * sqrt(sum(diff(ev(idx,:)).^2, 2));   % [m/s]
    f2 = sprintf('sbsp_weekly_dv_%s.csv', orbitType);
    writetable(table((1:numel(weekly_dv)).', weekly_dv, 'VariableNames', {'week','dv_mps'}), f2);
    fprintf('Wrote %s and %s (A = %d m^2, %d days); weekly delta-v [m/s]: %s\n', ...
        f1, f2, A, csv_days, mat2str(weekly_dv.', 3));
end

%% ----------------- Functions -----------------
function dydt = twoBody(t,y,mu)
    r = y(1:3); v = y(4:6);
    rnorm = norm(r);
    a = -mu * r / rnorm^3;
    dydt = [v; a];
end

function dydt = twoBody_plus_SRP(t,y,mu,P0,Cr,A,m,AU,omega_sun,eps_obl,sun_tracking,n_body)
    r = y(1:3); v = y(4:6);
    a_grav = -mu * r / norm(r)^3;
    dydt = [v; a_grav + srp_accel(t, r, P0, Cr, A, m, AU, omega_sun, eps_obl, sun_tracking, n_body)];
end

function a_srp = srp_accel(t, r, P0, Cr, A, m, AU, omega_sun, eps_obl, sun_tracking, n_body)
    % SRP acceleration [m/s^2] at time t and position r (column vector)
    % Sun position in inertial frame: circular path on the ecliptic, which
    % is tilted by the obliquity; t = 0 is the March equinox
    theta = omega_sun * t;
    r_sun = AU * [cos(theta); cos(eps_obl)*sin(theta); sin(eps_obl)*sin(theta)];
    s_hat = (r_sun - r);
    s_hat = s_hat / norm(s_hat); % unit vector from sat to Sun
    % Panel normal handling
    if sun_tracking
        cos_alpha = 1; % panels always face the Sun (best case)
    else
        n_hat = n_body / norm(n_body);
        cos_alpha = max(0, dot(n_hat, s_hat));
    end
    % SRP acceleration: acceleration away from Sun (negative sign)
    a_srp = - P0 * Cr * (A / m) * cos_alpha * s_hat; % [m/s^2]
    % Umbra (cylindrical shadow, as in the book): no SRP behind the Earth
    Re_shadow = 6378.137e3;                  % Earth's equatorial radius [m]
    u_sun = r_sun / norm(r_sun);             % Earth -> Sun
    proj = dot(r, u_sun);
    if proj <= 0 && norm(r - proj*u_sun) < Re_shadow
        a_srp = zeros(3, 1);
    end
end

function v_start = start_velocity(rhs, r0, a0, mu, T_orbit, opts, trim_mean_a)
    % Start velocity along +y. With trim_mean_a, its magnitude is trimmed so that
    % the mean semi-major axis over the first orbit equals a0.
    a_osc0 = a0;
    if trim_mean_a
        for it = 1:3
            v_start = [0; sqrt(mu*(2/a0 - 1/a_osc0)); 0];
            [~, y1] = ode45(rhs, linspace(0, T_orbit, 721), [r0; v_start], opts);
            a1 = osc_sma(y1(1:end-1,:), mu);            % one full period, uniform samples
            a_osc0 = a_osc0 - (mean(a1) - a0);
        end
    end
    v_start = [0; sqrt(mu*(2/a0 - 1/a_osc0)); 0];
end

function a = osc_sma(y, mu)
    % Osculating semi-major axis for each row [r v] of y
    rn = sqrt(sum(y(:,1:3).^2, 2));
    v2 = sum(y(:,4:6).^2, 2);
    a = 1 ./ (2./rn - v2/mu);
end

function e = osc_ecc(y, mu)
    % Osculating eccentricity for each row [r v] of y
    e = sqrt(sum(osc_ecc_vec(y, mu).^2, 2));
end

function ev = osc_ecc_vec(y, mu)
    % Osculating eccentricity vector for each row [r v] of y
    r = y(:,1:3); v = y(:,4:6);
    rn = sqrt(sum(r.^2, 2));
    v2 = sum(v.^2, 2);
    ev = ((v2 - mu./rn).*r - sum(r.*v, 2).*v) / mu;
end
