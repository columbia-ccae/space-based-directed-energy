%====================================================================
% SBSP Array Oscillation Model with Modal Analysis
% Out-of-plane bending of a deployable solar array (a cantilever wing)
% that is steered (slewed) about its root at a constant rate.
%
% Model: a chain of N rigid segments joined by rotational springs
% (Hencky bar chain), which converges to an Euler-Bernoulli cantilever
% as N grows:
%   - joint stiffness k = E*I/L_seg; the root joint, which carries only
%     half a segment of beam, has 2*E*I/L_seg;
%   - consistent (coupled) mass matrix of the rigid segments: rotating
%     one segment also moves every segment outboard of it;
%   - the same modal damping ratio zeta in every mode.
% Includes eigenanalysis (natural frequencies, mode shapes) and the exact
% time-domain response to the steering ramp (modal superposition).
% Assumes small deflections; gravity gradient, thermal loads and
% control-loop dynamics are not modelled.
% As in the book (Chapter 7, Figures 12-14): damping zeta = 0.001 (the book's 0.0001-0.001
% for space structures), the first 8 modes, a 120 s main run, and the book's
% angle / moment / stress figure with the yield and allowable lines.
%====================================================================
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 7.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2018b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 4 figures and a console summary.

clear; close all; clc;

%% =================== USER PARAMETERS ===============================
N = 10;                 % number of rigid segments
L_total = 20;           % total array length [m]
L_seg = L_total / N;    % segment length [m]
b = 1.2;                % panel width [m]
areal_mass = 10/3;      % mass per panel area [kg/m^2] (8 kg per 2 m x 1.2 m segment)
mass_per_seg = areal_mass * b * L_seg;   % mass per segment [kg]; the total mass does not depend on N
thickness = 0.010;      % equivalent solid-plate thickness for the bending stiffness [m]
t_face = 0.5e-3;        % face-sheet thickness of the sandwich panel [m] (thickness/2: solid plate)
zeta = 0.001;           % modal damping ratio (all modes); typical of space structures (0.0001-0.001)
deg_per_sec = 2.0;      % commanded steering rate [deg/s]
phi_final_deg = 30;     % total rotation angle [deg]
ringdown_periods = 3;   % simulated time after the ramp, in periods of mode 1 (sweep)
t_main = 120;           % duration of the main run [s] (at least the ramp plus ringdown_periods)
FOS = 1.5;              % factor of safety on yield stress

% --- Select material ('Al6061' or 'Composite') ----------------------
material = 'Al6061';    % options: 'Al6061' or 'Composite'
%====================================================================

%% ================= MATERIAL PROPERTIES =============================
% The material (of the face sheets) sets the bending stiffness and the
% yield stress. The mass is set separately (areal_mass); two 0.5 mm
% aluminium faces weigh 2.7 kg/m^2 of it.
switch material
    case 'Al6061'
        E = 69e9;                % Young's modulus [Pa]
        yield_stress = 275e6;    % yield stress [Pa]
        mat_label = 'Aluminum 6061-T6';
    case 'Composite'
        E = 130e9;               % effective in-plane modulus [Pa]
        yield_stress = 600e6;    % compressive/tensile allowable [Pa]
        mat_label = 'Carbon Fiber Composite';
    otherwise
        error('Unknown material selection.');
end
allowable = yield_stress / FOS;  % allowable stress [Pa]

fprintf('\n=== MATERIAL: %s ===\n', mat_label);
fprintf('E = %.1f GPa, yield = %.0f MPa, allowable (yield/FOS) = %.1f MPa\n',...
    E/1e9, yield_stress/1e6, allowable/1e6);
fprintf('Areal mass = %.2f kg/m^2, total mass = %.1f kg\n', ...
    mass_per_seg/(b*L_seg), N*mass_per_seg);

%% ================= GEOMETRIC PROPERTIES ============================
% Sandwich panel: two face sheets of thickness t_face on a lightweight core.
% The faces are spaced so that the panel has the bending stiffness of a solid
% plate of the given thickness; they carry the bending stress, which is
% therefore higher than in the solid plate. t_face = thickness/2 gives the
% solid plate.
I_sec = b * thickness^3 / 12;   % second moment of area [m^4]
d_face = sqrt((thickness^3/12 - t_face^3/6) / (2*t_face));   % face centroid to neutral axis [m]
c_sec = d_face + t_face/2;      % distance to outer fiber [m]
fprintf('Panel section: %.2f mm face sheets, %.1f mm overall; bending stress %.2f times that of a solid %.0f mm plate\n', ...
    t_face*1e3, 2*c_sec*1e3, c_sec/(thickness/2), thickness*1e3);

%% ================= STIFFNESS & MASS MATRICES =======================
% Segment angles theta_j are absolute; the hub (segment 0) follows the
% commanded angle phi(t). Joint j connects segment j-1 to segment j.
k_joint = E * I_sec / L_seg;            % joint stiffness [N*m/rad]
k_root = 2 * k_joint;                   % root joint stiffness [N*m/rad]
k_vec = [k_root, k_joint*ones(1,N-1)];  % stiffness of joints 1..N

K = k_joint * (2*eye(N) - diag(ones(N-1,1),1) - diag(ones(N-1,1),-1));
K(N,N) = k_joint;                       % free tip: one joint only
K(1,1) = K(1,1) - k_joint + k_root;     % stiffer root joint

% Consistent mass matrix (small relative rotations): segment i has its own
% inertia m*L^2/12 about its centre, and its rotation translates all
% segments outboard of it.
[jj, ii] = meshgrid(1:N, 1:N);
Mmat = mass_per_seg * L_seg^2 * ((N - max(ii,jj)) + 1/2);
Mmat(1:N+1:end) = mass_per_seg * L_seg^2 * ((N - (1:N)) + 1/3);

fprintf('\nJoint stiffness k = %.2e N*m/rad (root joint %.2e N*m/rad)\n', k_joint, k_root);

%% ================ EIGENANALYSIS (free vibration, base fixed) ======
% Solve generalized eigenproblem K*phi = omega^2 * M * phi
[Phi, D] = eig(K, Mmat);
[omega2, idx] = sort(diag(D));
Phi = Phi(:, idx);
Phi = Phi ./ sqrt(diag(Phi' * Mmat * Phi))';   % mass-normalised modes
omega_n = sqrt(omega2);
freqs_hz = omega_n / (2*pi);
modal_zeta = zeta * ones(N,1);

% Reference: first bending frequency of a uniform Euler-Bernoulli cantilever
mu = mass_per_seg / L_seg;                     % mass per unit length [kg/m]
f1_beam = (1.8751^2 / (2*pi)) * sqrt(E*I_sec / (mu * L_total^4));

n_modes_to_show = min(8, N);
fprintf('\nNatural frequencies (base fixed):\n');
for m = 1:n_modes_to_show
    fprintf(' mode %d: f = %.4f Hz (omega = %.3f rad/s)\n', m, freqs_hz(m), omega_n(m));
end
fprintf('Continuous-beam check: f1 = %.4f Hz (chain model %+.1f %%)\n', ...
    f1_beam, 100*(freqs_hz(1)/f1_beam - 1));
fprintf('Modal damping: zeta = %.3f in all modes\n', zeta);

% Mode shapes as transverse deflection along the array (max = 1)
x_joint = L_seg * (0:N)';                       % joint positions [m]
W_modes = [zeros(1,N); L_seg * cumsum(Phi, 1)]; % deflection at the joints
W_modes = W_modes ./ max(abs(W_modes), [], 1);
W_modes = W_modes .* sign(W_modes(end,:));      % tip deflection positive

%% ================= INPUT COMMAND (Base Rotation) ===================
deg2rad = pi/180;
omega_rate = deg_per_sec * deg2rad;    % [rad/s]
phi_final = phi_final_deg * deg2rad;   % [rad]
t_ramp = abs(phi_final) / omega_rate;  % ramp duration [s]
t_end = max(t_main, t_ramp + ringdown_periods / freqs_hz(1));

phi_cmd = @(t) omega_rate * min(max(t,0), t_ramp);

%% ================= TIME-DOMAIN RESPONSE ============================
% Relative angles q = theta - phi obey  M*q'' + C*q' + K*q = -M*1*phi''.
% The ramp starts and stops the rotation instantly, so phi'' is an
% impulse of +omega_rate at t = 0 and of -omega_rate at t = t_ramp, and
% each mode responds with its damped impulse response.
[t, q] = ramp_response(Phi, omega_n, zeta, Mmat, omega_rate, t_ramp, t_end, N);
theta = q + phi_cmd(t);                         % absolute segment angles [rad]

%% ================= POST-PROCESSING (moments & stresses) ============
dq = [q(:,1), diff(q, 1, 2)];                   % joint relative rotations [rad]
M = dq .* k_vec;                                % joint bending moments [N*m]
sigma = M * c_sec / I_sec;                      % bending stress [Pa]
w_tip = q * (L_seg * ones(N,1));                % tip deflection [m]

[sig_t, joint_t] = max(abs(sigma), [], 2);
[max_sigma, it] = max(sig_t);
max_tip = max(abs(w_tip));
fprintf('\nSteering ramp: %.0f deg at %.1f deg/s (%.1f s)\n', phi_final_deg, deg_per_sec, t_ramp);
fprintf('Peak bending stress = %.2f MPa (joint %d, t = %.1f s)\n', max_sigma/1e6, joint_t(it), t(it));
fprintf('Peak tip deflection = %.2f m (%.1f %% of the array length)\n', max_tip, 100*max_tip/L_total);
fprintf('Margin: allowable / peak = %.1f; factor of safety on yield = %.1f\n', ...
    allowable/max_sigma, yield_stress/max_sigma);
if max_tip > 0.1 * L_total
    warning('Tip deflection exceeds 10% of the array length: the small-deflection model is not accurate.');
end

%% ================= PLOTS ===========================================
% Angles and tip deflection
figure('Name','Segment Angles');
subplot(2,1,1);
plot(t, phi_cmd(t),'k--','LineWidth',1.2); hold on;
seg_plot = unique([1, min(3,N), min(5,N)]);   % segments 1, 3 and 5 (fewer if N < 5)
plot(t, theta(:,seg_plot),'LineWidth',1);
legend([{'Base \phi(t)'}, arrayfun(@(j) sprintf('\\theta_%d', j), seg_plot, 'UniformOutput', false)], ...
    'Location','Best');
xlabel('Time [s]'); ylabel('Angle [rad]');
title(sprintf('Base and Segment Angles (%s)',mat_label)); grid on;

subplot(2,1,2);
plot(t, w_tip);
xlabel('Time [s]'); ylabel('Tip deflection [m]');
title('Tip Deflection Relative to the Rigidly Rotated Array'); grid on;

% Angles, moments and stress (the book's Figure 13)
figure('Name','Angles, Moments and Stress');
subplot(3,1,1);
plot(t, phi_cmd(t),'k--','LineWidth',1.2); hold on;
plot(t, theta(:,seg_plot),'LineWidth',1);
legend([{'Base \phi(t)'}, arrayfun(@(j) sprintf('\\theta_%d', j), seg_plot, 'UniformOutput', false)], ...
    'Location','southeast');
xlabel('Time [s]'); ylabel('Angle [rad]'); grid on;

subplot(3,1,2);
plot(t, M);
xlabel('Time [s]'); ylabel('Moment [N\cdotm]'); grid on;

subplot(3,1,3);
plot(t, sigma/1e6); hold on;
yline(yield_stress/1e6, 'r--', 'Yield');
yline(allowable/1e6, 'r:', 'Allowable (FOS)');
ylim([min(0, 1.1*min(sigma(:))/1e6), 1.25*yield_stress/1e6]);
xlabel('Time [s]'); ylabel('Stress [MPa]'); grid on;

% Peak stress vs steering rate sweep. Each run continues for
% ringdown_periods after its ramp ends, so the stop transient is included.
% Rates whose tip deflection exceeds 10% of the length are flagged: the
% small-deflection model is not accurate there.
rates = [0.2 0.5 1 2 5 10]; % deg/s sweep
peak_stress_vs_rate = zeros(size(rates));
peak_tip_vs_rate = zeros(size(rates));

for ii = 1:length(rates)
    omega_rate_i = rates(ii) * deg2rad;
    t_ramp_i = abs(phi_final) / omega_rate_i;
    t_end_i = t_ramp_i + ringdown_periods / freqs_hz(1);
    [~, q_i] = ramp_response(Phi, omega_n, zeta, Mmat, omega_rate_i, t_ramp_i, t_end_i, N);
    sigma_i = ([q_i(:,1), diff(q_i, 1, 2)] .* k_vec) * c_sec / I_sec;
    peak_stress_vs_rate(ii) = max(abs(sigma_i(:)));
    peak_tip_vs_rate(ii) = max(abs(q_i * (L_seg * ones(N,1))));
    if peak_tip_vs_rate(ii) > 0.1 * L_total
        note = '  <- over 10% of the length';
    else
        note = '';
    end
    fprintf(' rate %5.1f deg/s -> peak stress %6.2f MPa, peak tip deflection %5.2f m%s\n', ...
        rates(ii), peak_stress_vs_rate(ii)/1e6, peak_tip_vs_rate(ii), note);
end
large_defl = peak_tip_vs_rate > 0.1 * L_total;
if any(large_defl)
    warning(['Steering-rate sweep: at %s deg/s the tip deflection exceeds 10%% of the ' ...
        'array length, so these stresses are not accurate.'], strjoin(compose('%g', rates(large_defl)), ', '));
end

figure('Name','Peak Stress vs Steering Rate');
h_peak = plot(rates, peak_stress_vs_rate/1e6,'-o','LineWidth',1.4); hold on;
xlabel('Steering rate [deg/s]');
ylabel('Peak Stress [MPa]');
title(sprintf('Peak Stress vs Steering Rate (%s)',mat_label));
grid on;
yline(allowable/1e6,'r:','Allowable (yield/FOS)');
if any(large_defl)
    h_large = plot(rates(large_defl), peak_stress_vs_rate(large_defl)/1e6, 'rx', 'MarkerSize', 10, 'LineWidth', 1.5);
    legend([h_peak, h_large], {'Peak stress', 'Tip deflection > 10% of length (not accurate)'}, 'Location', 'northwest');
end

%% ============== PLOT MODE SHAPES (first few modes) ================
figure('Name','Mode Shapes');
num_plot = min(8, N);
h_row = 0.86 / num_plot;                          % stacked rows, one per mode
for m = 1:num_plot
    axes('Position', [0.06, 0.10 + (num_plot - m)*h_row, 0.90, 0.92*h_row]);
    plot(0:N, W_modes(:,m),'o-','LineWidth',1.2,'MarkerSize',3);   % joint 0 = root, joint N = tip
    xlim([0 N]); ylim([-1.4 1.4]); yticks([]); grid on;
    if m < num_plot, xticklabels([]); else, xlabel('Segment index (0 = root)'); end
    text(0.01, 0.80, sprintf('Mode %d: f = %.4f Hz, \\zeta = %.4f', m, freqs_hz(m), modal_zeta(m)), ...
        'Units', 'normalized');
end

fprintf('\n=== Modal summary ===\n');
for m = 1:num_plot
    fprintf(' mode %d: f = %.4f Hz, zeta = %.4f\n', m, freqs_hz(m), modal_zeta(m));
end
fprintf('\n=== Simulation Complete ===\n');

%% ================== SUPPORT FUNCTION ===============================
function [t, q] = ramp_response(Phi, omega_n, zeta, Mmat, omega_rate, t_ramp, t_end, n_modes)
% Exact response of the relative angles q (one column per segment) to a
% constant-rate ramp of duration t_ramp, by superposition of the lowest
% n_modes mass-normalised modes.
    n_modes = min(n_modes, numel(omega_n));
    Phi_r = Phi(:, 1:n_modes);
    w = omega_n(1:n_modes)';
    wd = w * sqrt(1 - zeta^2);
    Gamma = (Phi_r' * Mmat * ones(size(Mmat,1),1))';     % participation factors
    n_t = ceil(t_end * 20 * max(w) / (2*pi)) + 1;        % >= 20 samples per period
    t = linspace(0, t_end, max(n_t, 2001))';
    % impulse response, zero before the impulse; max(s,0) keeps exp() from overflowing
    % to Inf for s < 0 (0*Inf would give NaN, which max() silently ignores)
    h = @(s) (s >= 0) .* exp(-zeta * w .* max(s, 0)) .* sin(wd .* s) ./ wd;
    eta = -omega_rate * Gamma .* (h(t) - h(t - t_ramp));  % modal coordinates
    q = eta * Phi_r';
end
