% thermal_nodal_example_clean_4_node_SBSP.m
% 4-node spacecraft thermal network example
% Steady state, radiator-area trade, a pulsed electronics load (with and without a
% thermal buffer at the electronics), and orbit-dependent environmental heating.
% Revised October 2026: electronics limit and buffer in the pulse case; cosine solar
% heating by default (the step model is an option).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 3 figures and a console summary.

clear; clc; close all;

%% -------------------- Physical constants & environment --------------------
sigma   = 5.670374419e-8;     % Stefan-Boltzmann [W/m^2/K^4]
TspaceK = 3.0;                % Deep-space sink [K]
Qparasitic = 50;              % Parasitic absorbed heat at radiator [W]

%% -------------------- Design parameters (editable) -------------------------
% Thermal resistances between nodes (K/W)
R12 = 0.08;   % Node1 <-> Node2
R23 = 0.03;   % Node2 <-> Node3
R34 = 0.02;   % Node3 <-> Node4

% Radiator properties
A_rad   = 3.0;    % Radiator area [m^2]
eps_rad = 0.85;   % Radiator hemispherical emissivity [-]

% Heat load at Node 1
P1_nominal = 500;    % Steady heat [W]
P1_pulse   = 1500;   % Pulse amplitude [W] (additional)
t_pulse    = 300;    % Pulse duration [s]
t_period   = 5400;   % Repetition period [s]

% Lumped thermal capacitances [J/K]
C1 = 1500;   % Electronics pallet
C2 = 4000;   % Cold plate / vapor chamber
C3 = 3000;   % Transport line
C4 = 5000;   % Radiator panel

% Electronics limit and thermal buffer for the pulse case
T1_limit = 85;      % maximum electronics temperature [degC]
C_buffer = 10000;   % buffer at the electronics (node 1), e.g. phase-change material or a
                    % heat spreader [J/K]; used in a second transient run. A buffer at the
                    % cold plate (node 2) barely helps: during the pulse most of the
                    % temperature rise is across R12, between node 1 and node 2.

%% -------------------- Pack helper structs & checks -------------------------
R = struct('R12',R12,'R23',R23,'R34',R34);
rad = struct('A',A_rad,'eps',eps_rad,'sigma',sigma,'Tspace',TspaceK,'Qpar',Qparasitic);

% Capacitance vector (and protect against zeros that would create div-by-zero)
C = [C1; C2; C3; C4];
zeroC = (C <= 0);
if any(zeroC)
    warning('One or more capacitances are non-positive. Substituting small value to avoid divide-by-zero.');
    C(zeroC) = eps*1e6;  % tiny substitute but nonzero
end

%% -------------------- 1) Steady-state solve (nonlinear radiator) ----------
P1 = P1_nominal;                 % steady heat for steady-state solve
T4_guess = 320;                  % initial guess [K]

% Use fzero with a bracket if possible to improve robustness:
% Try bracket [200, 500] and fall back to single-guess fzero if bracket fails.
try
    T4_ss = fzero(@(T4) residual_radiator(T4, P1, R, rad), [200, 500]);
catch
    T4_ss = fzero(@(T4) residual_radiator(T4, P1, R, rad), T4_guess);
end

[T1_ss, T2_ss, T3_ss] = linear_backsolve_nodes123(T4_ss, P1, R);

fprintf('Steady-state solution:\n');
fprintf('  T1 (electronics) = %.2f degC\n', T1_ss - 273.15);
fprintf('  T2 (cold plate)  = %.2f degC\n', T2_ss - 273.15);
fprintf('  T3 (transport)   = %.2f degC\n', T3_ss - 273.15);
fprintf('  T4 (radiator)    = %.2f degC\n', T4_ss - 273.15);

q_rad_flux = rad.eps * rad.sigma * (T4_ss^4 - rad.Tspace^4); % W/m^2
fprintf('  Radiator flux    = %.1f W/m^2, total Q_rad = %.1f W\n', q_rad_flux, q_rad_flux*rad.A);

%% -------------------- 2) Radiator area sweep (trade study) ----------------
A_list = linspace(1.5, 6.0, 20);   % [m^2]
T1_list = zeros(size(A_list));
T4_list = zeros(size(A_list));

for k = 1:numel(A_list)
    rad_k = rad; rad_k.A = A_list(k);
    try
        T4_k = fzero(@(T4) residual_radiator(T4, P1, R, rad_k), [200, 500]);
    catch
        T4_k = fzero(@(T4) residual_radiator(T4, P1, R, rad_k), 320);
    end
    [T1_k, ~, ~] = linear_backsolve_nodes123(T4_k, P1, R);
    T1_list(k) = T1_k;
    T4_list(k) = T4_k;
end

% Plot area sweep
figure('Name','Radiator Area Sweep','NumberTitle','off');
tiledlayout(1,2,'Padding','compact','TileSpacing','compact');

nexttile;
plot(A_list, T1_list - 273.15, '-o','LineWidth',1.2); grid on;
xlabel('Radiator area [m^2]'); ylabel('T1 electronics [^\circC]');
title('Electronics temp vs radiator area');

nexttile;
plot(A_list, T4_list - 273.15, '-s','LineWidth',1.2); grid on;
xlabel('Radiator area [m^2]'); ylabel('T4 radiator [^\circC]');
title('Radiator temp vs area');

%% -------------------- 3) Transient simulation (pulsed load) ----------------
t_end = 2 * t_period;                      % simulate two cycles
T0 = [T1_ss; T2_ss; T3_ss; T4_ss];          % initial conditions (K)

odefun = @(t,T) thermal_ode(t, T, R, rad, P1_nominal, P1_pulse, t_pulse, t_period, C);

opts = odeset('RelTol',1e-6,'AbsTol',1e-8,'MaxStep',10);
[t_out, T_out] = ode15s(odefun, [0 t_end], T0, opts);

% Same pulse with a thermal buffer at the electronics
C_buf = C + [C_buffer; 0; 0; 0];
odefun_buf = @(t,T) thermal_ode(t, T, R, rad, P1_nominal, P1_pulse, t_pulse, t_period, C_buf);
[t_buf, T_buf] = ode15s(odefun_buf, [0 t_end], T0, opts);

% Plot transient temperatures
figure('Name','Transient Temperatures','NumberTitle','off');
plot(t_out, T_out - 273.15,'LineWidth',1.2); grid on; hold on;
plot(t_buf, T_buf(:,1) - 273.15, 'k--', 'LineWidth', 1.2);
yline(T1_limit, 'r:', sprintf('Electronics limit %.0f ^\\circC', T1_limit), 'LineWidth', 1.2);
xlabel('Time [s]'); ylabel('Temperature [^\circC]');
legend({'T1 electronics','T2 cold plate','T3 transport','T4 radiator', ...
    sprintf('T1 with %.0f kJ/K buffer', C_buffer/1e3)},'Location','best');
title('Transient Response with Pulsed Load');

% Peak temperatures
T1_peak = max(T_out(:,1));
T2_peak = max(T_out(:,2));
T1_peak_buf = max(T_buf(:,1));
fprintf('\nTransient peaks:\n  T1_peak = %.2f degC,  T2_peak = %.2f degC\n', T1_peak-273.15, T2_peak-273.15);
fprintf('  With a %.0f kJ/K buffer at the electronics: T1_peak = %.2f degC\n', C_buffer/1e3, T1_peak_buf-273.15);
if T1_peak - 273.15 > T1_limit
    warning('The electronics peak (%.0f degC) exceeds the %.0f degC limit: the pulse needs buffering at the electronics or a lower R12.', ...
        T1_peak - 273.15, T1_limit);
end

%% 4) Orbit-dependent heating model
% (from the authors' Word document 'TCS Matlab Model for Basic Orbit-dependent Heating.docx')
T_orbit = 5400;   % orbit period [s], ~90 min LEO
frac_eclipse = 0.35;  % fraction of orbit in eclipse

% Environmental heat absorbed by the radiator
Q_sun = 200;   % absorbed solar + albedo [W]: constant while sunlit ('step') or the peak ('cosine')
Q_eclipse = 50; % absorbed Earth IR [W], always present
solar_model = 'cosine';   % 'cosine': solar part ~ cos of the angle from the subsolar point
                          % (zenith-facing radiator on a nadir-pointing spacecraft);
                          % 'step': constant Q_sun while sunlit

% Overwrite ODE with orbit-dependent load at radiator
rad_orbit = rad;
odefun_orbit = @(t,T) thermal_ode_orbit(t, T, R, rad_orbit, ...
                        P1_nominal, P1_pulse, t_pulse, t_period, C, ...
                        T_orbit, frac_eclipse, Q_sun, Q_eclipse, solar_model);

[t_orbit_out, T_orbit_out] = ode15s(odefun_orbit, [0 2*T_orbit], T0, opts);

% Radiator mean temperature in sunlight and in eclipse (time averages over both orbits)
tg = linspace(0, 2*T_orbit, 4001)';
T4g = interp1(t_orbit_out, T_orbit_out(:,4), tg) - 273.15;
sunlit = mod(tg, T_orbit) <= (1-frac_eclipse)*T_orbit;
fprintf('\nOrbit-dependent heating (%s solar model): radiator mean %.1f degC sunlit, %.1f degC in eclipse\n', ...
    solar_model, mean(T4g(sunlit)), mean(T4g(~sunlit)));

% Orbital angle, counted on over both orbits (0-720 deg; mod 360 drew retrace lines)
theta2_deg = 360 * t_orbit_out / T_orbit;

% Plot temperatures vs orbit angle
figure('Name','Orbit-Dependent Temperatures');
plot(theta2_deg, T_orbit_out - 273.15,'LineWidth',1.3);
xlim([0 720]); set(gca, 'XTick', 0:90:720);
xlabel('Orbital angle over two orbits [deg]'); ylabel('Temperature [^\circC]');
legend({'T1 electronics','T2 cold plate','T3 transport','T4 radiator'},'Location','best');
title(sprintf('Thermal response vs orbital position (%s solar model)', solar_model));
grid on;

%% -------------------- FUNCTIONS (local) -----------------------------------
function F = residual_radiator(T4, P1, R, rad)
% Residual at radiator node for steady-state solve.
% Given T4 [K], compute T1..T3 then enforce energy balance at node 4.
    [~, ~, T3] = linear_backsolve_nodes123(T4, P1, R);
    Qcond_43 = (T4 - T3)/R.R34;                         % conduction W (4->3 positive if T4>T3)
    Qrad_4   = rad.eps * rad.sigma * (T4^4 - rad.Tspace^4) * rad.A; % radiation W (positive if T4 > Tspace)
    F = Qcond_43 + Qrad_4 - rad.Qpar;                   % zero at steady state: Qrad = Q34 + Qpar (parasitic heat absorbed)
end

function [T1, T2, T3] = linear_backsolve_nodes123(T4, P1, R)
% Solve linear 3x3 system for nodes 1..3 given T4 and P1.
    R12 = R.R12; R23 = R.R23; R34 = R.R34;
    A = [ (1/R12),       (-1/R12),                 0; ...
          (-1/R12), (1/R12 + 1/R23),         (-1/R23); ...
               0,        (-1/R23),    (1/R23 + 1/R34) ];
    b = [ P1; 0; T4/R34 ];
    T = A\b;
    T1 = T(1); T2 = T(2); T3 = T(3);
end

function dTdt = thermal_ode(t, T, R, rad, P1_nom, P1_pulse, t_pulse, t_period, C)
% Lumped-capacitance transient ODEs:
% C_i * dTi/dt = net heat into node i
    T1 = T(1); T2 = T(2); T3 = T(3); T4 = T(4);

    % Conduction flows (positive from first node to later node)
    Q12 = (T1 - T2)/R.R12;
    Q23 = (T2 - T3)/R.R23;
    Q34 = (T3 - T4)/R.R34;

    % Radiator radiation (W)
    Qrad4 = rad.eps * rad.sigma * (T4^4 - rad.Tspace^4) * rad.A;

    % Pulsed power: square pulse starting at t=0 of width t_pulse every t_period.
    in_pulse = (mod(t, t_period) < t_pulse);  % logical (true during pulse)
    P1 = P1_nom + double(in_pulse) * P1_pulse;

    % Energy balances (net heat into node i)
    dT1dt = (-Q12 + P1) / C(1);          % node1: source P1, conduction to node2
    dT2dt = ( Q12 - Q23) / C(2);         % node2
    dT3dt = ( Q23 - Q34) / C(3);         % node3
    dT4dt = ( Q34 - Qrad4 + rad.Qpar) / C(4);  % node4: conduction in, radiation out, parasitic in

    dTdt = [dT1dt; dT2dt; dT3dt; dT4dt];
end

function dTdt = thermal_ode_orbit(t, T, R, rad, ...
    P1_nom, P1_pulse, t_pulse, t_period, C, ...
    T_orbit, frac_eclipse, Q_sun, Q_eclipse, solar_model)

    T1=T(1); T2=T(2); T3=T(3); T4=T(4);

    % Conduction
    Q12 = (T1 - T2)/R.R12;
    Q23 = (T2 - T3)/R.R23;
    Q34 = (T3 - T4)/R.R34;

    % Radiator radiation
    Qrad4 = rad.eps * rad.sigma * (T4^4 - rad.Tspace^4) * rad.A;

    % Pulsed power at Node 1
    in_pulse = (mod(t, t_period) <= t_pulse);
    P1 = P1_nom + (in_pulse)*P1_pulse;

    % Orbit-dependent environmental heat at the radiator. The orbit starts at eclipse
    % exit; the sunlit arc is followed by the eclipse, and the subsolar point is in
    % the middle of the sunlit arc.
    t_orb = mod(t, T_orbit);
    in_sun = (t_orb <= (1-frac_eclipse)*T_orbit);
    Qenv = Q_eclipse;
    if in_sun
        if strcmp(solar_model, 'step')
            Qenv = Q_sun;
        else
            phi = 2*pi*(t_orb/T_orbit - (1-frac_eclipse)/2);   % angle from the subsolar point
            Qenv = Q_eclipse + (Q_sun - Q_eclipse)*max(0, cos(phi));
        end
    end

    % Energy balances
    dT1dt = (-Q12 + P1)/C(1);
    dT2dt = ( Q12 - Q23)/C(2);
    dT3dt = ( Q23 - Q34)/C(3);
    dT4dt = ( Q34 - Qrad4 + Qenv)/C(4);   % environmental heat is absorbed (adds load)

    dTdt = [dT1dt; dT2dt; dT3dt; dT4dt];
end
