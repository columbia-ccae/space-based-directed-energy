% launch_stress_model.m
% Basic stress estimation for a sensitive component during launch
% - Component + mount approximated as SDOF under base excitation
% - Random vibration: integrate response PSDs via FRF to base acceleration PSD
% - Optional sine response: transmissibility-based response at selected frequencies
% - Convert transmitted base shear to bracket bending stress; compare to allowable
% The natural frequency fn of the component on its mount is an input (from a
% modal test or FEM of the real load path: brackets, fasteners, the panel).
% The response depends only on m, fn, zeta and the input spectrum. The bracket
% is a representative strength element that turns the transmitted force into
% a root bending stress; since the compliances of a load path add up, it must
% be at least as stiff on its own as the whole mount (checked).
% As in the book (Chapter 7, Section 7.3.3.1) the bracket is sized for FoS = 1.40
% against the 276 MPa yield of Al-6061-T6 (12.35 mm; 162 Hz on its own), giving
% 65.7 MPa rms and 197.1 MPa at 3 sigma; the script prints the thickness needed for
% strength and for stiffness. Revised October 2026.
%
% References:
% [1] NASA GEVS GSFC-STD-7000 (random vibration methodology and spectra)
% [2] ECSS-E-ST-32-10 (structural factors of safety for spaceflight hardware)
% [3] Harris & Piersol, Shock and Vibration Handbook (FRFs and random vib)
% [4] Inman, Engineering Vibration (SDOF base excitation theory)
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 7.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2018b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures and a console summary.

clear; clc; close all;

%% 0) Constants and toggles
g0 = 9.80665;            % gravitational acceleration [m/s^2]
useSine = true;          % set to true to compute a simple sine response example

%% 1) Mechanical + damping properties of the component (edit as needed)
m   = 5.0;               % mass [kg]
fn  = 120;               % natural frequency [Hz] of the component on its mount (input)
zeta= 0.02;              % damping ratio (2% typical for metal structures with joints)

wn  = 2*pi*fn;           % natural rad/s
c   = 2*zeta*m*wn;       % viscous damping [N*s/m]
k   = m*wn^2;            % stiffness [N/m]

%% 2) Bracket geometry and material for stress computation
% Representative strength element: a cantilever of length L with rectangular
% section b x h, the component at its tip. A real mount is not a single planar
% bracket; its stiffness is the input fn.
L   = 0.05;              % bracket length [m]
b   = 0.020;             % width [m]
h   = 12.352e-3;         % thickness [m], sized for FoS = 1.40 at 3 sigma (book, Section 7.3.3.1)
Izz = b*h^3/12;          % area moment of inertia [m^4]
c_y = h/2;               % distance to outer fiber [m]
E_br = 69e9;             % Young's modulus [Pa] (Al alloy)
sigma_yield = 276e6;     % yield strength [Pa] (Al-6061-T6, as in the book)
FoS_min = 1.4;           % minimum factor of safety target

%% 3) Launch-like random vibration base acceleration PSD (one-sided g^2/Hz)
% A notional GEVS-like spectrum (piecewise) for demonstration:
% 20-100 Hz: +3 dB/octave, 100-700 Hz: flat, 700-2000 Hz: -3 dB/octave
f_min = 20; f_max = 2000; Nf = 5000;
f = logspace(log10(f_min), log10(f_max), Nf); % Hz

% Define breakpoints and levels (adjust as per your launcher spec)
f_bp = [20, 100, 700, 2000];            % Hz
G2_flat = 0.04;                         % flat level [g^2/Hz] (example)
Sg = zeros(size(f));                    % initialize PSD in g^2/Hz

% Build piecewise PSD in g^2/Hz
for i=1:length(f)
    if f(i) < f_bp(1)
        Sg(i) = 0; % below start
    elseif f(i) < f_bp(2)
        % +3 dB/octave slope: multiply by (f/f1)^(+1)
        Sg(i) = G2_flat * (f(i)/f_bp(2))^(+1);
    elseif f(i) < f_bp(3)
        Sg(i) = G2_flat;
    elseif f(i) <= f_bp(4)
        % -3 dB/octave slope: multiply by (f/f2)^(-1)
        Sg(i) = G2_flat * (f(i)/f_bp(3))^(-1);
    else
        Sg(i) = 0;
    end
end

% Convert to SI: base acceleration PSD Sa [ (m/s^2)^2 / Hz ]
Sa = (g0^2) * Sg;

% Check overall GRMS (integrate one-sided PSD)
a_base_rms = sqrt(trapz(f, Sa));           % [m/s^2]
a_base_grms= a_base_rms / g0;              % [g_rms]
fprintf('Base random vib level: %.2f g_rms over %.0f-%.0f Hz\n', a_base_grms, f_min, f_max);

%% 4) Frequency Response Functions (FRFs) for base acceleration excitation
% Relative coordinate z = x - y, with equation: m z'' + c z' + k z = - m a_base
% From this, FRFs to base acceleration a_base (harmonic) at angular frequency w:
% H_z(ω)      = Z / A_base = -m / ( -m ω^2 + j c ω + k )
% H_rel_acc   = z'' / A_base = (-ω^2) * H_z
% H_abs_acc   = a / A_base   = z''/A_base + 1 = H_rel_acc + 1
% H_trans     = (k + j c ω) Z / A_base = (k + j c ω) * H_z  (shear transmitted to base)

w = 2*pi*f;                 % rad/s
jw = 1i*w;
Hz   = -m ./ ( -m*(w.^2) + 1i*c*w + k );          % [m / (m/s^2)]
Hrel = -(w.^2) .* Hz;                              % [ (m/s^2) / (m/s^2) ]
Habs = Hrel + 1;                                   % [ (m/s^2) / (m/s^2) ]
Htrn = (k + 1i*c*w) .* Hz;                         % [ N / (m/s^2) ]

%% 5) Response PSDs and RMS values
% Acceleration (absolute) RMS at the component
Sa_resp = (abs(Habs).^2) .* Sa;                    % [ (m/s^2)^2 / Hz ]
a_resp_rms = sqrt(trapz(f, Sa_resp));              % [m/s^2]
a_resp_grms= a_resp_rms / g0;                      % [g_rms]

% Relative displacement RMS: Hz is already displacement per unit base acceleration
% [m/(m/s^2)], so Sz = |Hz|^2 * Sa (no extra 1/w^4 factor)
Sz_resp = (abs(Hz).^2) .* Sa;                      % [ m^2 / Hz ]
z_rms = sqrt(trapz(f, Sz_resp));                   % [m]

% Transmitted base shear RMS (force into bracket root)
SF_resp = (abs(Htrn).^2) .* Sa;                    % [ N^2 / Hz ]
F_rms = sqrt(trapz(f, SF_resp));                   % [N]
F_3sigma = 3*F_rms;                                % 3σ peak design force (Gaussian assumption)

% Bending stress at bracket root from shear force at tip (cantilever approximation)
% M = F * L, sigma = M*c / Izz
sigma_rms = (F_rms * L) * (c_y) / Izz;             % [Pa]
sigma_3sigma = 3 * sigma_rms;                      % [Pa]
FoS_3sigma = sigma_yield / sigma_3sigma;

fprintf('Component absolute acceleration: %.2f g_rms (3-sigma ~ %.2f g)\n', a_resp_grms, 3*a_resp_grms);
fprintf('Relative displacement RMS: %.3e m (peak ~ %.3e m)\n', z_rms, 3*z_rms);
fprintf('Transmitted base shear: F_rms = %.1f N (3-sigma ~ %.1f N)\n', F_rms, F_3sigma);
fprintf('Bracket root stress: sigma_rms = %.1f MPa (3-sigma ~ %.1f MPa)\n', sigma_rms/1e6, sigma_3sigma/1e6);
fprintf('Factor of Safety at 3-sigma: FoS = %.2f (target >= %.2f)\n', FoS_3sigma, FoS_min);

% Consistency and sizing of the bracket
k_br  = 3*E_br*Izz/L^3;                          % bracket tip stiffness [N/m]
fn_br = sqrt(k_br/m)/(2*pi);                     % bracket alone with the component [Hz]
h_strength = sqrt(6*FoS_min*F_3sigma*L/(sigma_yield*b));   % 3-sigma stress = sigma_yield/FoS_min
h_stiff    = (4*k*L^3/(E_br*b))^(1/3);           % bracket alone as stiff as the mount
fprintf('Bracket alone: fn = %.0f Hz (whole mount: %.0f Hz)\n', fn_br, fn);
fprintf('Bracket thickness needed: %.1f mm for FoS >= %.1f, %.1f mm to be as stiff as the mount\n', ...
    h_strength*1e3, FoS_min, h_stiff*1e3);
if fn_br < fn
    warning('The bracket alone (%.0f Hz) is softer than the whole mount (%.0f Hz): its geometry is inconsistent with fn.', fn_br, fn);
end

%% 6) Optional: simple sine vibration response at a few discrete frequencies
if useSine
    fprintf('\nSine vibration check (peak response at selected frequencies):\n');
    f_sine = [fn*0.8, fn, fn*1.2];               % near resonance points
    A_base_g = 1.5;                               % base sine acceleration amplitude [g_peak], edit as needed
    A_base = A_base_g * g0;                       % [m/s^2]
    for fs = f_sine
        ws = 2*pi*fs;
        Hz_s   = -m / ( -m*(ws^2) + 1i*c*ws + k );
        Habs_s = - (ws^2)*Hz_s + 1;
        Htrn_s = (k + 1i*c*ws) * Hz_s;
        a_peak = abs(Habs_s) * A_base;            % [m/s^2]
        F_peak = abs(Htrn_s) * A_base;            % [N]
        sigma_peak = (F_peak * L) * c_y / Izz;    % [Pa]
        fprintf('  f = %5.1f Hz: a_peak = %5.1f g, F_peak = %6.1f N, sigma_peak = %6.1f MPa\n', ...
            fs, a_peak/g0, F_peak, sigma_peak/1e6);
    end
end

%% 7) Plots for insight
figure('Name','Base and Response Acceleration PSDs');
loglog(f, sqrt(Sa)/g0, 'k-', 'LineWidth',1.2); hold on;
loglog(f, sqrt(Sa_resp)/g0, 'r-', 'LineWidth',1.5);
grid on; xlabel('Frequency [Hz]'); ylabel('Spectral accel density [g/\surdHz]');
legend('Base (input)','Component absolute (response)','Location','best');
title('Acceleration PSDs (one-sided)');

figure('Name','Transmitted Force PSD and Relative Disp PSD');
subplot(1,2,1);
loglog(f, sqrt(SF_resp), 'b-', 'LineWidth',1.5); grid on;
xlabel('Frequency [Hz]'); ylabel('Force spectral density [N/\surdHz]');
title('Transmitted base shear (to bracket)');

subplot(1,2,2);
loglog(f, sqrt(Sz_resp), 'm-', 'LineWidth',1.5); grid on;
xlabel('Frequency [Hz]'); ylabel('Rel. disp spectral density [m/\surdHz]');
title('Relative displacement at mount');

%% 8) What to adjust / extend
% - Replace the PSD (Sg) with your launcher random vibration spec
% - Calibrate fn and zeta from modal test or FEM
% - Update bracket geometry/material; for multiple brackets, distribute force per bracket
%   (the response does not depend on the bracket, only on m, fn and zeta)
% - Add shock (SRS) as needed; add acoustic coupling if panel response is needed
% - Compare sigma_3sigma to allowables with appropriate margins (limit/yield/ultimate)
