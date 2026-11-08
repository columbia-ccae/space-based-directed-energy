% battery_multi_orbit_thermal_coupling.m
% Battery temperature over one LEO, MEO and GEO orbit (sunlit/eclipse) and the resulting
% Arrhenius-scaled capacity fade.
% From the authors' Word document "Multi-Orbit Battery Degradation Model with Thermal Coupling .docx".
% Revised October 2026: eclipse fraction (asin), eclipse-driven thermal profile,
% Arrhenius rate referenced to a reference temperature.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures and a console summary.

% Multi-Orbit Battery Degradation Model with Thermal Coupling
% -----------------------------------------------------------
% Models orbital heating profiles for LEO, MEO, GEO
% Uses those temps to drive Arrhenius-based battery degradation
% Plots both thermal profiles and battery fade

clear; clc; close all;

%% Constants
R_gas = 8.314;          % J/mol-K
Re = 6371e3;            % Earth radius [m]
mu = 3.986e14;          % Earth GM [m^3/s^2]

% Orbit cases (altitude in meters)
orbit_cases = struct( ...
    'name', {'LEO','MEO','GEO'}, ...
    'altitude', {700e3, 20000e3, 35786e3} );

N_points = 2000;         % time resolution per orbit
N_cycles = 1000;         % number of battery cycles
duty_cycle = 0.5;        % 50% duty cycle

% Thermal boundary values
T_sunlit = 320;          % [K] hot case (sunlit part of the orbit)
T_eclipse = 260;         % [K] cold case (eclipse)

% Battery degradation parameters
Ea_degradation = 60000;   % J/mol
degradation_constant = 5e-4; % fade constant per cycle at T_ref (and 100% duty)
T_ref = 298;              % [K] reference temperature of degradation_constant

%% Loop through orbits
figure('Name','Orbital Thermal Profiles');
hold on; grid on;
colors = lines(numel(orbit_cases));

capacity_results = struct;
legend_txt = cell(1, numel(orbit_cases));

for idx = 1:numel(orbit_cases)
    alt = orbit_cases(idx).altitude;
    orbit_radius = Re + alt;

    % Orbital period
    T_period = 2*pi*sqrt(orbit_radius^3/mu); % [s]
    t_vec = linspace(0, T_period, N_points+1);
    t_vec = t_vec(1:end-1);                  % one full period, uniform samples

    % Eclipse fraction (cylindrical shadow, Sun in the orbit plane: the
    % longest eclipse of the year)
    eclipse_fraction = asin(Re/orbit_radius)/pi;

    % Orbital thermal profile: sunlit at T_sunlit, eclipse (centred on
    % mid-orbit) at T_eclipse
    phase = t_vec / T_period;                % 0..1 over one orbit
    in_eclipse = abs(phase - 0.5) < eclipse_fraction/2;
    T_orbit = T_sunlit * ones(size(t_vec));
    T_orbit(in_eclipse) = T_eclipse;

    % Plot thermal profile (time as a fraction of the orbit)
    plot(phase, T_orbit, 'LineWidth', 2, 'Color', colors(idx,:));
    legend_txt{idx} = sprintf('%s (period %.0f min, eclipse %.0f min)', ...
        orbit_cases(idx).name, T_period/60, eclipse_fraction*T_period/60);

    % ---- Battery degradation simulation ----
    % Arrhenius factor relative to T_ref, averaged over the orbit (the rate
    % is averaged, not the temperature)
    k_rel = mean(exp(-Ea_degradation/R_gas * (1./T_orbit - 1/T_ref)));
    capacity_fraction = ones(1, N_cycles + 1);         % cycles 0..N_cycles
    for n = 2:N_cycles + 1
        capacity_fraction(n) = capacity_fraction(n-1) * ...
            exp(-degradation_constant * duty_cycle * k_rel);
    end
    capacity_results(idx).orbit = orbit_cases(idx).name;
    capacity_results(idx).cycles = 0:N_cycles;
    capacity_results(idx).capacity = capacity_fraction;
    fprintf('%s: eclipse fraction %.3f (%.1f min of %.1f min), mean T %.1f K, Arrhenius factor %.2f, capacity after %d cycles %.3f\n', ...
        orbit_cases(idx).name, eclipse_fraction, eclipse_fraction*T_period/60, T_period/60, ...
        mean(T_orbit), k_rel, N_cycles, capacity_fraction(end));
end

xlabel('Time in Orbit [fraction of the orbital period]');
ylabel('Temperature [K]');
title('Orbital Thermal Profiles: LEO vs MEO vs GEO');
legend(legend_txt,'Location','best');
ylim([T_eclipse-10, T_sunlit+10]);

%% Plot battery degradation comparison
figure('Name','Battery Capacity Fade');
hold on; grid on;

for idx = 1:numel(orbit_cases)
    plot(capacity_results(idx).cycles, ...
         capacity_results(idx).capacity, ...
         'LineWidth', 2, 'Color', colors(idx,:));
end
xlabel('Cycle Count');
ylabel('Remaining Capacity Fraction');
title('Battery Degradation Across Orbits');
legend({orbit_cases.name},'Location','best');
