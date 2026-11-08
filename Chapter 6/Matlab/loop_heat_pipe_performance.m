%% Loop Heat Pipe (LHP) Performance Model
% Maximum heat transport of a loop heat pipe vs transport distance (the length of
% the vapour line and of the liquid line) for ammonia, propylene and ethane.
%
% Model: capillary limit. The capillary pressure of the primary wick, 2*sigma/r_p,
% must balance the pressure losses at the mass flow m = Q/h_fg:
%   - vapour and liquid lines: Darcy-Weisbach friction, laminar (64/Re) or
%     turbulent (Blasius, 0.316*Re^-0.25);
%   - primary wick: Darcy flow through the wick thickness;
%   - gravity: an adverse elevation of the evaporator above the condenser
%     (zero in orbit).
% The largest Q that satisfies the balance is the capillary limit. A second limit
% comes from the available temperature difference and the evaporator and condenser
% thermal resistances, Q <= dT/(R_evap + R_cond). The achievable heat transport is
% the smaller of the two. Other limits (boiling, sonic, entrainment), the
% compensation chamber and vapour compressibility are not modelled.
% Fluid properties at each fluid's normal boiling point, as in the book's Table 1
% (Chapter 6): latent heat, liquid density and liquid viscosity from Table 1; surface
% tension and vapour density and viscosity at the same point from the NIST Chemistry
% WebBook. Geometry: illustrative values for a small LHP.
% Revised October 2026: capillary-limit model; properties as in the book's Table 1.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure and a console summary.
clear; clc; close all;

% -----------------------------------------------------------
% User Inputs
% -----------------------------------------------------------
L_vec = linspace(0.1, 5, 100);  % m, transport distance (vapour and liquid line length)

% Geometry (illustrative values for a small loop heat pipe)
d_v = 4.0e-3;     % m, vapour line inner diameter
d_l = 2.5e-3;     % m, liquid line inner diameter
r_p = 1.2e-6;     % m, effective pore radius of the primary wick (sintered nickel)
K_w = 3e-14;      % m^2, wick permeability
t_w = 5e-3;       % m, wick thickness (flow length through the wick)
D_e = 22e-3;      % m, evaporator (wick outer) diameter
L_e = 0.15;       % m, evaporator active length
h_adv = 0;        % m, adverse elevation of the evaporator above the condenser (0 in orbit)
g = 9.81;         % m/s^2, only used when h_adv > 0

% Thermal limit
dT = 50;          % K, temperature difference available between heat source and sink
R_evap = 0.02;    % K/W, evaporator (wick) thermal resistance
R_cond = 0.01;    % K/W, condenser thermal resistance

% -----------------------------------------------------------
% Fluid Properties at the normal boiling point (1 atm): h_fg, rho_l, mu_l from the
% book's Table 1; sigma, rho_v, mu_v from the NIST Chemistry WebBook
% -----------------------------------------------------------
fluids = {'Ammonia (239.8 K)', 'Propylene (225.5 K)', 'Ethane (184.6 K)'};
%         sigma      rho_l    rho_v    h_fg       mu_l       mu_v       P_sat
%         [N/m]      [kg/m^3] [kg/m^3] [J/kg]     [Pa*s]     [Pa*s]     [Pa]
props = [ 0.03417    682.0     0.8848  1369.5e3   0.27e-3    8.063e-6   101325;
          0.01678    613.9     2.36     438.96e3  0.23e-3    6.37e-6    101325;
          0.01619    546.5     2.056    489.4e3   0.16e-3    5.78e-6    101325];

% -----------------------------------------------------------
% Performance Calculation
% -----------------------------------------------------------
A_v = pi*d_v^2/4;                 % m^2, vapour line cross-section
A_l = pi*d_l^2/4;                 % m^2, liquid line cross-section
A_w = pi*D_e*L_e;                 % m^2, wick outer area
Q_th = dT / (R_evap + R_cond);    % W, thermal limit

nF = numel(fluids);
dP_cap = zeros(nF, 1);
Q_cap = zeros(nF, numel(L_vec));
for i = 1:nF
    [sig, rho_l, rho_v, h_fg, mu_l, mu_v] = deal(props(i,1), props(i,2), props(i,3), ...
        props(i,4), props(i,5), props(i,6));
    dP_cap(i) = 2*sig/r_p;                    % Pa, maximum capillary pressure
    dP_grav = rho_l*g*h_adv;                  % Pa, adverse gravity head
    if dP_grav >= dP_cap(i)
        warning('%s: the adverse elevation exceeds the capillary pressure; no transport.', fluids{i});
        continue
    end
    for j = 1:numel(L_vec)
        balance = @(Q) dP_loss(Q, L_vec(j), rho_l, rho_v, h_fg, mu_l, mu_v, ...
            d_v, d_l, A_v, A_l, K_w, t_w, A_w) + dP_grav - dP_cap(i);
        Q_cap(i,j) = fzero(balance, [1e-3, 1e7]);   % W, capillary limit
    end
end
Q_max = min(Q_cap, Q_th);                     % W, achievable heat transport

% -----------------------------------------------------------
% Plot Results
% -----------------------------------------------------------
figure('Name','Loop heat pipe heat transport vs distance');
styles = {'r-', 'b--', 'g-.'};
for i = 1:nF
    plot(L_vec, Q_cap(i,:), styles{i}, 'LineWidth', 2); hold on;
end
yline(Q_th, 'k:', 'LineWidth', 1.5);
xlabel('Transport Distance (m)');
ylabel('Maximum Heat Transport Q (W)');
title('Loop Heat Pipe: Capillary Limit vs Transport Distance');
legend([fluids, {sprintf('Thermal limit dT/(R_{evap}+R_{cond}) = %.0f W', Q_th)}], 'Location', 'northeast');
grid on;

% -----------------------------------------------------------
% Console Summary
% -----------------------------------------------------------
L_show = [0.5 1 2 5];
fprintf('Thermal limit dT/(R_evap + R_cond) = %.0f W\n', Q_th);
fprintf('Capillary limit (W) vs transport distance; achievable Q is the smaller of the two:\n');
fprintf('%-18s %10s', 'Fluid', 'dP_cap');
fprintf('%9.1f m', L_show); fprintf('\n');
for i = 1:nF
    fprintf('%-18s %7.1f kPa', fluids{i}, dP_cap(i)/1e3);
    fprintf('%11.0f', interp1(L_vec, Q_cap(i,:), L_show)); fprintf('\n');
end

%% -------------------- Local functions --------------------
function dP = dP_loss(Q, L, rho_l, rho_v, h_fg, mu_l, mu_v, d_v, d_l, A_v, A_l, K_w, t_w, A_w)
% Pressure losses (Pa) of the loop at heat load Q (W)
    m = Q / h_fg;                                    % kg/s, mass flow
    dP = line_dp(m, L, rho_v, mu_v, d_v, A_v) ...    % vapour line
       + line_dp(m, L, rho_l, mu_l, d_l, A_l) ...    % liquid line
       + mu_l*m*t_w / (rho_l*K_w*A_w);               % primary wick (Darcy)
end

function dP = line_dp(m, L, rho, mu, d, A)
% Darcy-Weisbach pressure drop (Pa) of a straight line of length L
    u = m / (rho*A);                                 % m/s, mean velocity
    Re = rho*u*d/mu;
    if Re < 2300
        f = 64/Re;                                   % laminar
    else
        f = 0.316*Re^-0.25;                          % turbulent, smooth tube (Blasius)
    end
    dP = f * (L/d) * rho*u^2/2;
end
