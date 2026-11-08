% sbsp_stationkeeping_propellant.m
% Monthly delta-v and propellant to keep a Sun-tracking PV platform on station
% against solar radiation pressure (SRP), for array areas of 20-2000 m^2 at four
% altitudes.
% From the authors' Word document "Matlab code for Orbital Drift Correction Calculations.docx".
%
% Model: for a Sun-tracking array, the SRP acceleration F = P0*Cr*A/m has an
% almost fixed direction over an orbit. Averaged over a circular orbit it does not
% change the semi-major axis, but it makes the eccentricity grow perpendicular to
% the Sun at de/dt = 3F/(2v) (see sbsp_srp_drift.m). A tangential burn dv changes
% e by 2*dv/v, so cancelling the growth costs dv = (3/4)*F*t, independent of the
% altitude. The force is off in eclipse; with the Sun in the orbit plane (worst
% case) the eclipse arc, of half-angle beta = asin(Re/r) around the anti-Sun point,
% removes the fraction (3*beta - sin(2*beta)/2)/(3*pi) of the growth. The result
% is an upper bound for eccentricity control: strategies that let the eccentricity
% vector follow the Sun within a tolerance need less. Atmospheric drag is
% negligible at these altitudes and is not modelled.
% Revised October 2026: eccentricity-control model, eclipse of each orbit, 4000 kg.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 8.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: console tables.

clear; clc;

% --- Constants and parameters ---
Re = 6371e3;              % Earth radius [m]
P0 = 4.56e-6;             % solar radiation pressure at 1 AU [N/m^2]
Cr = 1.3;                 % reflectivity coefficient (as in sbsp_srp_drift.m)
Isp = 2200;               % thruster specific impulse [s]
g0 = 9.80665;             % standard gravity [m/s^2]
m0 = 4000;                % satellite mass [kg] (as in sbsp_srp_drift.m)
t_month = 30*86400;       % one month [s]
N_burns = 4;              % tangential burns per month (weekly)

altitudes = [2000e3, 10000e3, 20000e3, 36000e3];   % [m]
array_sizes = [20, 100, 500, 1000, 1300, 2000];   % [m^2]

% --- Loop through altitudes ---
AllResults = struct('alt_km', {}, 'table', {});   % all tables, for later use
for h = altitudes
    r = Re + h;                                    % orbital radius [m]
    beta = asin(Re/r);                             % half-angle of the eclipse arc [rad]
    ecl_time = beta/pi;                            % eclipse fraction of the orbit
    ecl_effect = (3*beta - sin(2*beta)/2)/(3*pi);  % fraction of the eccentricity growth lost in eclipse

    Results = zeros(numel(array_sizes), 5);
    for k = 1:numel(array_sizes)
        A = array_sizes(k);
        F = P0*Cr*A/m0;                                % SRP acceleration [m/s^2]
        dv_month = 0.75*F*t_month*(1 - ecl_effect);    % eccentricity control [m/s per month]
        dv_full = F*t_month*(1 - ecl_time);            % full SRP impulse, for comparison [m/s per month]
        m_prop = m0*(1 - exp(-dv_month/(Isp*g0)));     % propellant (Tsiolkovsky) [kg per month]
        Results(k,:) = [A, dv_month, dv_month/N_burns, m_prop, dv_full];
    end

    % --- Display grouped results ---
    fprintf('\n=== Altitude: %.0f km (eclipse up to %.1f %% of the orbit) ===\n', h/1e3, 100*ecl_time);
    ResultsTable = array2table(Results, 'VariableNames', {'ArrayArea_m2', ...
        'DeltaV_m_per_s_month', 'DeltaV_per_burn_m_per_s', 'Propellant_kg_month', 'FullSRPImpulse_m_per_s_month'});
    disp(ResultsTable);
    AllResults(end+1) = struct('alt_km', h/1e3, 'table', ResultsTable); %#ok<SAGROW>
end
