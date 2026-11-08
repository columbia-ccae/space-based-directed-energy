% AO_model_LEO.m
% Atomic oxygen (AO) in low Earth orbit: number density, ram flux and material
% erosion from 200 to 2000 km altitude, for solar minimum and solar maximum.
%
% Model (an educational approximation, not an empirical atmosphere model such as
% NRLMSISE-00):
%  - Temperature: Bates-type profile T(z) = T_inf - (T_inf - 200 K)*exp(-(z - 120 km)/50 km),
%    with exospheric temperature T_inf = 800 K (solar minimum) or 1400 K (solar maximum).
%  - Density: diffusive equilibrium of atomic oxygen above the 200 km reference level,
%    n(z) = n0*(T0/T(z))*exp(-integral of m*g/(k*T) dz), with gravity falling off with
%    altitude. n0 = 2e15 m^-3 (solar minimum) and 1e16 m^-3 (solar maximum) at 200 km,
%    of the order of NRLMSISE-00 values. The model is valid only above 200 km.
%  - Flux on a ram-facing surface: n*v_orbit (circular orbit; co-rotation of the
%    atmosphere and the thermal velocity of the atoms are neglected).
%  - Erosion depth rate = flux * erosion yield. Kapton H: 3.0e-24 cm^3/atom, the reference
%    value used to define Kapton-equivalent AO fluence. SiO2: 3e-26 cm^3/atom, an assumed
%    small value (silica coatings are used to protect polymers from atomic oxygen).
% Example result: Kapton erodes by about 470 um/yr at 400 km at solar maximum.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 12.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019a or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 3 figures (density, flux, erosion rate in um/yr at solar maximum).

clear; clc; close all;

%% ===============================
% 1. CONSTANTS
% ===============================
kB = 1.380649e-23;      % Boltzmann constant [J/K]
g0 = 9.80665;           % standard gravity [m/s^2]
Re = 6371e3;            % mean Earth radius [m]
mu = 3.986004418e14;    % Earth's gravitational parameter [m^3/s^2]
mO = 16 * 1.66054e-27;  % mass of an oxygen atom [kg]

%% ===============================
% 2. ALTITUDE GRID
% ===============================
alt_km = linspace(100,2000,600);
alt_m  = alt_km * 1000;

%% Reference altitude
h0 = 200e3;
[~, i0] = min(abs(alt_m - h0));

%% ===============================
% 3. SOLAR CONDITIONS
% ===============================
T_inf_min = 800;     % exospheric temperature, solar minimum [K]
T_inf_max = 1400;    % exospheric temperature, solar maximum [K]

n0_min = 2e15;       % AO number density at 200 km, solar minimum [m^-3]
n0_max = 1e16;       % AO number density at 200 km, solar maximum [m^-3]

%% ===============================
% 4. TEMPERATURE MODEL
% ===============================
T_min = T_inf_min - (T_inf_min - 200).*exp(-(alt_m - 120e3)/50000);
T_max = T_inf_max - (T_inf_max - 200).*exp(-(alt_m - 120e3)/50000);

%% ===============================
% 5. GRAVITY VARIATION
% ===============================
g = g0 * (Re ./ (Re + alt_m)).^2;

%% ===============================
% 6. ATOMIC OXYGEN DENSITY
% ===============================
n_min = NaN(size(alt_m));
n_max = NaN(size(alt_m));

dz = diff(alt_m);

for i = i0:length(alt_m)

    y_min = mO .* g(i0:i) ./ (kB .* T_min(i0:i));
    y_max = mO .* g(i0:i) ./ (kB .* T_max(i0:i));

    integral_min = sum( (y_min(1:end-1)+y_min(2:end))/2 .* dz(i0:i-1) );
    integral_max = sum( (y_max(1:end-1)+y_max(2:end))/2 .* dz(i0:i-1) );

    n_min(i) = n0_min * (T_min(i0)/T_min(i)) * exp(-integral_min);
    n_max(i) = n0_max * (T_max(i0)/T_max(i)) * exp(-integral_max);
end

%% ===============================
% 7. ORBITAL VELOCITY
% ===============================
r = Re + alt_m;
v_orbit = sqrt(mu ./ r);     % m/s

%% ===============================
% 8. ATOMIC OXYGEN FLUX
% ===============================
F_min = n_min .* v_orbit;    % atoms/m²/s
F_max = n_max .* v_orbit;

%% ===============================
% 9. EROSION YIELDS
% ===============================
% Convert reaction efficiency from cm³/atom to m³/atom
Y_kapton = 3e-24 * 1e-6;     % Kapton H [m^3/atom]
Y_sio2   = 3e-26 * 1e-6;     % SiO2 (assumed small value) [m^3/atom]

erosion_kapton_min = F_min * Y_kapton;
erosion_kapton_max = F_max * Y_kapton;

erosion_sio2_min = F_min * Y_sio2;
erosion_sio2_max = F_max * Y_sio2;

%% ===============================
% 10. PLOTS
% ===============================

% ---- Density ----
figure('Color','w');
if ~isempty(which('theme')), theme(gcf, 'light'); end   % white figure also in MATLAB's dark theme
semilogx(n_min, alt_km,'k-','LineWidth',2); hold on
semilogx(n_max, alt_km,'k--','LineWidth',2)
grid on
xlabel('Atomic Oxygen Number Density (m^{-3})')
ylabel('Altitude (km)')
title('Atomic Oxygen Density vs Altitude')
legend('Solar Minimum','Solar Maximum','Location','southwest')
set(gca,'FontSize',13)
ylim([200 2000])   % model starts at the 200 km reference altitude


% ---- Flux ----
figure('Color','w');
if ~isempty(which('theme')), theme(gcf, 'light'); end   % white figure also in MATLAB's dark theme
semilogx(F_min, alt_km,'b-','LineWidth',2); hold on
semilogx(F_max, alt_km,'b--','LineWidth',2)
grid on
xlabel('Atomic Oxygen Flux (atoms/m^{2}/s)')
ylabel('Altitude (km)')
title('Atomic Oxygen Flux vs Altitude')
legend('Solar Minimum','Solar Maximum','Location','southwest')
set(gca,'FontSize',13)
ylim([200 2000])   % model starts at the 200 km reference altitude


% ---- Erosion ----
figure('Color','w');
if ~isempty(which('theme')), theme(gcf, 'light'); end   % white figure also in MATLAB's dark theme
ms_to_um_per_yr = 1e6 * 365.25*24*3600;   % m/s -> micrometres per year
semilogx(erosion_kapton_max*ms_to_um_per_yr, alt_km,'r-','LineWidth',2); hold on
semilogx(erosion_sio2_max*ms_to_um_per_yr, alt_km,'g-','LineWidth',2)
grid on
xlabel('Erosion Rate (\mum/yr)')
ylabel('Altitude (km)')
title('Atomic Oxygen Erosion Rate (Solar Maximum)')
legend('Kapton','SiO_2','Location','southwest')
set(gca,'FontSize',13)
ylim([200 2000])   % model starts at the 200 km reference altitude