%====================================================================
% SBSP Array Model for 1300 m^2 PV Array
% Same model as SBSP_Array_Oscillation_Model_with_Modal_Analysis.m
% (rigid-segment chain with consistent mass matrix, modal damping),
% applied to a single strip of panels with a total area of 1300 m^2:
% - computes N and the segment mass from the area and the areal mass,
% - modal analysis, time-domain response to a steering ramp (modal
%   superposition of all modes) and peak stress vs steering rate.
% Assumes small deflections; the script warns when that no longer holds.
%====================================================================
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 7.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2018b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 3 figures and a console summary.

clear; close all; clc;

%% ============= USER PARAMETERS =====================================
area_PV = 1300;          % PV area [m^2]: a strip 1083 m long and 1.2 m wide
b = 1.2;                 % panel width [m]
target_Lseg = 2.0;       % target segment length [m]
areal_mass = 10/3;       % mass per area [kg/m^2] (8 kg per 2 m x 1.2 m segment)
thickness = 0.010;       % equivalent solid-plate thickness for the bending stiffness [m]
t_face = 0.5e-3;         % face-sheet thickness of the sandwich panel [m] (thickness/2: solid plate)
zeta = 0.02;             % modal damping ratio (all modes); space structures are often 0.0001-0.001,
                         % but that makes the dense time grid (10 decay times of the high modes) 20x longer
phi_final_deg = 30;      % commanded rotation [deg]
deg_per_sec = 2.0;       % steering rate for the time-domain run [deg/s]
ringdown_periods = 3;    % simulated time after the ramp, in periods of mode 1
FOS = 1.5;               % factor of safety on yield
material = 'Al6061';     % 'Al6061' or 'Composite'

n_eig = 8;               % number of modes to print and plot
n_modes_response = Inf;  % modes used in the time-domain response (Inf: all N; 40 gave a 10 deg/s peak 9 % low)
%====================================================================

%% ============== COMPUTED GEOMETRY & SEGMENTATION ==================
L_total = area_PV / b;                  % total length [m]
N = ceil(L_total / target_Lseg);        % number of segments (integer)
L_seg = L_total / N;                    % exact segment length used
n_eig = min(n_eig, N);                  % a short array has fewer modes

fprintf('\nPV area = %.1f m^2, panel width b = %.2f m -> L_total = %.3f m\n', area_PV, b, L_total);
fprintf('Using target L_seg = %.2f m -> N = %d segments, L_seg_exact = %.6f m\n', target_Lseg, N, L_seg);

%% ============== MASS & SECTION PROPERTIES =========================
m_total = areal_mass * area_PV;
mass_per_seg = m_total / N;

% Sandwich panel: two face sheets of thickness t_face, spaced to give the
% bending stiffness of a solid plate of the given thickness (see the 20 m script)
I_sec = b * thickness^3 / 12;        % section second moment [m^4]
d_face = sqrt((thickness^3/12 - t_face^3/6) / (2*t_face));   % face centroid to neutral axis [m]
c_sec = d_face + t_face/2;           % outer fiber [m]

fprintf('Total mass = %.2f kg, mass per segment = %.3f kg\n', m_total, mass_per_seg);
fprintf('Section I = %.3e m^4, c = %.3e m\n', I_sec, c_sec);

%% ============== MATERIAL PROPERTIES ===============================
switch material
    case 'Al6061'
        E = 69e9; yield_stress = 275e6; mat_label = 'Al6061-T6';
    case 'Composite'
        E = 130e9; yield_stress = 600e6; mat_label = 'Carbon Fiber Composite';
    otherwise
        error('Unknown material');
end
allowable = yield_stress / FOS;       % allowable stress [Pa]

k_joint = E * I_sec / L_seg;            % joint stiffness [N*m/rad]
k_root = 2 * k_joint;                   % root joint (half a segment to the clamp)
k_vec = [k_root, k_joint*ones(1,N-1)];  % stiffness of joints 1..N
fprintf('Material: %s, E=%.3e Pa, yield=%.1f MPa, k=%.3e N*m/rad\n', mat_label, E, yield_stress/1e6, k_joint);

%% ============== GLOBAL MATRICES ===================================
% Stiffness: tridiagonal chain, stiffer root joint, free tip
K = k_joint * (2*eye(N) - diag(ones(N-1,1),1) - diag(ones(N-1,1),-1));
K(N,N) = k_joint;
K(1,1) = K(1,1) - k_joint + k_root;

% Consistent mass matrix (full: each segment's rotation moves all
% segments outboard of it)
[jj, ii] = meshgrid(1:N, 1:N);
Mmat = mass_per_seg * L_seg^2 * ((N - max(ii,jj)) + 1/2);
Mmat(1:N+1:end) = mass_per_seg * L_seg^2 * ((N - (1:N)) + 1/3);

%% ============== EIGENANALYSIS =====================================
fprintf('\nSolving the eigenproblem (N = %d)...\n', N);
[Phi, D] = eig(K, Mmat);
[omega2, idx] = sort(diag(D));
Phi = Phi(:, idx);
Phi = Phi ./ sqrt(diag(Phi' * Mmat * Phi))';   % mass-normalised modes
omega = sqrt(omega2);
freqs_hz = omega / (2*pi);
modal_zeta = zeta * ones(N,1);

mu = mass_per_seg / L_seg;
f1_beam = (1.8751^2 / (2*pi)) * sqrt(E*I_sec / (mu * L_total^4));

fprintf('Computed modes (lowest %d):\n', n_eig);
for m = 1:n_eig
    fprintf(' mode %d: f = %.3e Hz (period %.2f h)\n', m, freqs_hz(m), 1/freqs_hz(m)/3600);
end
fprintf('Continuous-beam check: f1 = %.3e Hz (chain model %+.2f %%)\n', ...
    f1_beam, 100*(freqs_hz(1)/f1_beam - 1));

% Mode shapes as transverse deflection along the array (max = 1)
x_joint = L_seg * (0:N)';
W_modes = [zeros(1,n_eig); L_seg * cumsum(Phi(:,1:n_eig), 1)];
W_modes = W_modes ./ max(abs(W_modes), [], 1);
W_modes = W_modes .* sign(W_modes(end,:));

%% ============== TIME-DOMAIN RESPONSE (base ramp) ==================
deg2rad = pi/180;
omega_rate = deg_per_sec * deg2rad;
phi_final = phi_final_deg * deg2rad;
t_ramp = abs(phi_final) / omega_rate;
t_end = t_ramp + ringdown_periods / freqs_hz(1);
phi_cmd = @(t) omega_rate * min(max(t,0), t_ramp);

% Output operators: joint stresses (all joints) and tip deflection
Dq = eye(N) - diag(ones(N-1,1), -1);            % joint relative rotations
S_op = diag(k_vec) * Dq * c_sec / I_sec;        % q -> joint stresses [Pa]
joints_plot = unique(max(1, round([1, N/4, N/2])));   % joints shown in the plots
B_op = [S_op(joints_plot,:); L_seg*ones(1,N); eye(1,N)];  % stresses, tip, q_1

fprintf('\nTime-domain response (%d modes, %.1f h)...\n', min(n_modes_response, N), t_end/3600);
[t, Y, sig_joint_max] = ramp_response(Phi, omega, zeta, Mmat, omega_rate, t_ramp, t_end, ...
    n_modes_response, B_op, S_op);
sigma_plot = Y(:, 1:numel(joints_plot));
w_tip = Y(:, end-1);
theta_1 = Y(:, end) + phi_cmd(t);

[max_sigma, j_max] = max(sig_joint_max);
max_tip = max(abs(w_tip));
fprintf('\nSteering ramp: %.0f deg at %.1f deg/s (%.1f s)\n', phi_final_deg, deg_per_sec, t_ramp);
fprintf('Peak bending stress = %.2f MPa (joint %d of %d)\n', max_sigma/1e6, j_max, N);
fprintf('Peak tip deflection = %.1f m (%.1f %% of the array length)\n', max_tip, 100*max_tip/L_total);
fprintf('Yield = %.1f MPa, allowable (yield/FOS) = %.1f MPa, margin = allowable/peak = %.1f\n',...
    yield_stress/1e6, allowable/1e6, allowable/max_sigma);
if max_tip > 0.1 * L_total
    warning(['Tip deflection exceeds 10% of the array length: the small-deflection ' ...
        'model is not accurate, and the stresses are not meaningful.']);
end

%% ============== PARAM SWEEP: PEAK STRESS vs STEERING RATE =========
rates = [0.2 0.5 1 2 5 10]; % deg/s
peak_stress_vs_rate = zeros(size(rates));
peak_tip_vs_rate = zeros(size(rates));
fprintf('\nSteering-rate sweep:\n');
for ii = 1:length(rates)
    omega_rate_i = rates(ii) * deg2rad;
    t_ramp_i = abs(phi_final) / omega_rate_i;
    t_end_i = t_ramp_i + ringdown_periods / freqs_hz(1);
    [~, Y_i, sig_i] = ramp_response(Phi, omega, zeta, Mmat, omega_rate_i, t_ramp_i, t_end_i, ...
        n_modes_response, L_seg*ones(1,N), S_op);
    peak_stress_vs_rate(ii) = max(sig_i);
    peak_tip_vs_rate(ii) = max(abs(Y_i));
    fprintf(' rate %5.1f deg/s -> peak stress %7.2f MPa, peak tip deflection %7.1f m\n', ...
        rates(ii), peak_stress_vs_rate(ii)/1e6, peak_tip_vs_rate(ii));
end

%% ============== PLOTS =============================================
% Mode shapes
figure('Name','Mode Shapes','NumberTitle','off');
for m = 1:n_eig
    subplot(n_eig,1,m);
    plot(x_joint, W_modes(:,m), '-', 'LineWidth', 1.2);
    ylabel(sprintf('mode %d',m));
    title(sprintf('Mode %d: f=%.3e Hz, zeta=%.4f', m, freqs_hz(m), modal_zeta(m)));
    grid on;
end
xlabel('Distance from root [m]');

% Angles, tip deflection and stress vs time
t_h = t / 3600;
figure('Name','Angles & Stress','NumberTitle','off');
subplot(3,1,1);
plot(t_h, phi_cmd(t),'k--','LineWidth',1.2); hold on;
plot(t_h, theta_1,'LineWidth',1);
legend('base \phi(t)','\theta_1 (root segment)');
xlabel('Time [h]'); ylabel('Angle [rad]'); grid on;

subplot(3,1,2);
plot(t_h, w_tip);
xlabel('Time [h]'); ylabel('Tip deflection [m]'); grid on;

subplot(3,1,3);
plot(t_h, sigma_plot/1e6);
xlabel('Time [h]'); ylabel('Stress [MPa]'); grid on;
legend(compose('joint %d', joints_plot));
title(sprintf('Bending stress (allowable %.0f MPa)', allowable/1e6));

figure('Name','Peak Stress vs Rate','NumberTitle','off');
plot(rates, peak_stress_vs_rate/1e6, '-o', 'LineWidth', 1.4);
xlabel('Steering rate [deg/s]'); ylabel('Peak stress [MPa]');
title(sprintf('Peak Stress vs Steering Rate (%s)', mat_label));
grid on; yline(allowable/1e6,'r:','Allowable (yield/FOS)');

fprintf('\nScript complete.\n');

%% ================= SUPPORT FUNCTION ===============================
function [t, Y, out_max] = ramp_response(Phi, omega_n, zeta, Mmat, omega_rate, t_ramp, t_end, n_modes, B, S)
% Exact response to a constant-rate ramp of duration t_ramp, by
% superposition of the lowest n_modes mass-normalised modes. Returns the
% outputs B*q over time and, for the outputs S*q, their maximum absolute
% value over time (computed in blocks to limit memory).
% Time grid: at least 20 samples per period of the highest mode until the
% modes above n_low have decayed (10 time constants after the ramp), then
% at least 20 samples per period of mode n_low, with the lowest n_low modes only.
    n_modes = min(n_modes, numel(omega_n));
    n_low = min(40, n_modes);
    Phi_r = Phi(:, 1:n_modes);
    w = omega_n(1:n_modes)';
    wd = w * sqrt(1 - zeta^2);
    Gamma = (Phi_r' * Mmat * ones(size(Mmat,1),1))';     % participation factors
    if n_modes > n_low
        t_dense = min(t_end, t_ramp + 10 / (zeta * w(n_low+1)));
    else
        t_dense = t_end;
    end
    t = linspace(0, t_dense, max(ceil(t_dense * 20 * max(w) / (2*pi)) + 1, 2001))';
    n_dense = numel(t);
    if t_dense < t_end
        t2 = linspace(t_dense, t_end, max(ceil((t_end - t_dense) * 20 * w(n_low) / (2*pi)) + 1, 2))';
        t = [t; t2(2:end)];
    end
    % impulse response of modes m, zero before the impulse; max(s,0) keeps exp() from
    % overflowing to Inf for s < 0 (0*Inf would give NaN, which max() silently ignores)
    h = @(s, m) (s >= 0) .* exp(-zeta * w(m) .* max(s, 0)) .* sin(wd(m) .* s) ./ wd(m);
    BPhi = (B * Phi_r)';
    SPhi = (S * Phi_r)';
    Y = zeros(numel(t), size(B,1));
    out_max = zeros(1, size(S,1));
    blk = 20000;
    for i0 = 1:blk:numel(t)
        k = i0:min(i0+blk-1, numel(t));
        if k(1) > n_dense, m = 1:n_low; else, m = 1:n_modes; end
        eta = -omega_rate * Gamma(m) .* (h(t(k), m) - h(t(k) - t_ramp, m));
        Y(k,:) = eta * BPhi(m,:);
        out_max = max(out_max, max(abs(eta * SPhi(m,:)), [], 1));
    end
end
