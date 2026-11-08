% power_beaming_end2end.m
% End-to-end RF power beaming loss analysis and visualization
% - Distances: 1e-3 m to 4e8 m (0.001 m to 400,000 km)
% - Frequencies: user-selectable (vector)
% - Transmit antennas: isotropic, horn (aperture a x b, efficiency), parabolic dish (D, efficiency)
% - Receive side: rectenna of fixed area and efficiency -> frequency-dependent Gr via Ae = eta*Area
% - Atmosphere: presets vacuum, clear air, light rain, heavy rain. Gaseous loss is a crude
%   clear-air model over a slab; rain uses the ITU-R P.838-3 specific attenuation over an
%   effective rain path
% - Plots:
%   1) FSPL + atmosphere vs distance for each frequency, as linear gain factor |H| and in dB
%      (antenna-independent propagation; FSPL is set to 0 dB for R <= lambda/(4*pi), where the
%      far-field formula would turn negative, as in the book's Section 9.2)
%   2) Total link loss (including Tx/Rx gains) vs distance for each antenna type and frequency
%   3) Received power vs distance for a selected frequency, per antenna type
% - Near-field (R < Fraunhofer distance) shaded warnings for horn and dish cases
% - Link loss / received power use the Goubau beam-collection efficiency, which equals
%   Friis in the far field but cannot exceed eta_rect*Pt at short range; for the isotropic
%   radiator the exact share of its power that falls on the rectenna disk is used
% Revised October 2026: |H| = 10^(-L/20), beam-collection limit, FSPL clamp, P.838-3 rain.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 9.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 4 figures and a console summary.

clear; clc; close all;

%% 1) User parameters
% Frequencies to analyze [Hz]
freqs = [915e6, 2.45e9, 5.8e9, 10e9];   % edit as desired

% Distance vector [m]: 1e-3 m to 4e8 m (400,000 km)
R = logspace(-3, log10(4e8), 2000).';   % column vector

% Transmit power
Pt_W   = 1e6;                 % 1 MW example (adjust for your study)
Pt_dBW = 10*log10(Pt_W);      % dBW

% Receive rectenna (effective aperture -> Gr)
A_rect_m2   = 1e6;            % 1 km^2 rectenna (example)
eta_rect    = 0.8;            % rectification/collection efficiency

% Transmit antenna definitions
% 1) Isotropic radiator (Gt = 0 dBi by definition)
% 2) Pyramidal horn: aperture a x b and efficiency
horn.a   = 2.0;               % aperture dimension a [m] (E-plane)
horn.b   = 2.0;               % aperture dimension b [m] (H-plane)
horn.eta = 0.65;              % aperture efficiency (typical 0.6–0.8)

% 3) Parabolic dish: diameter D and efficiency
dish.D   = 10.0;              % dish diameter [m]
dish.eta = 0.60;              % aperture efficiency (0.5–0.7 typical)

% Atmosphere mode (affects L_atm): 'vacuum' | 'clearAir' | 'rainLight' | 'rainHeavy'
atmMode = 'clearAir';
% Effective atmospheric thickness [km] traversed by the beam (slant). For space-to-ground, ~10–20 km typical.
atmThickness_km = 15;
% Rain (ITU-R P.838-3, circular polarisation): rain rates and effective path length through rain
rainRate_light_mmh = 5;       % light rain [mm/h]
rainRate_heavy_mmh = 25;      % heavy rain [mm/h]
rainPath_km = 5;              % effective path through rain [km] (rain height ~3-5 km; longer on slant paths)

% Plot options
freqColors = lines(numel(freqs));  % color per frequency
selFreqIdx = 2;                    % index of frequency for received power plot (e.g., 2.45 GHz)

%% 2) Pre-allocations
Nf = numel(freqs);
FSPL_dB = zeros(numel(R), Nf);
L_atm_dB = zeros(1, Nf);       % per-frequency atmospheric loss (constant w.r.t. R in this simple model)
gamma_rain = zeros(1, Nf);     % rain specific attenuation [dB/km]
Gt_iso_dBi = zeros(1, Nf);
Gt_horn_dBi = zeros(1, Nf);
Gt_dish_dBi = zeros(1, Nf);
Gr_rect_dBi = zeros(1, Nf);
Rff_horn = zeros(1, Nf);
Rff_dish = zeros(1, Nf);

%% 3) Loop frequencies and compute terms
for k = 1:Nf
    f = freqs(k);
    lambda = 3e8 / f;

    % FSPL(dB) vs R, set to 0 dB for R <= lambda/(4*pi), where the far-field formula
    % would give a loss below 0 dB (a gain)
    FSPL_dB(:,k) = max(20*log10(4*pi*R/lambda), 0);

    % Atmosphere loss: gases over the slab plus rain over the rain path
    % (independent of R beyond the atmosphere)
    alpha = specificAtten_dBperkm(f, atmMode);            % gaseous, dB/km, crude approximation
    switch lower(atmMode)
        case 'rainlight', rainRate = rainRate_light_mmh;
        case 'rainheavy', rainRate = rainRate_heavy_mmh;
        otherwise,        rainRate = 0;
    end
    gamma_rain(k) = rainAtten_dBperkm(f, rainRate);       % rain, dB/km (ITU-R P.838-3)
    L_atm_dB(k) = alpha * atmThickness_km + gamma_rain(k) * rainPath_km;

    % Transmit gains
    Gt_iso_dBi(k)  = 0;                                   % isotropic
    Gt_horn_dBi(k) = 10*log10( horn.eta * 4*pi*(horn.a*horn.b) / (lambda^2) );
    Gt_dish_dBi(k) = 10*log10( dish.eta * (pi*dish.D / lambda)^2 );

    % Receive rectenna gain
    Gr_rect_dBi(k) = 10*log10( 4*pi*eta_rect*A_rect_m2 / lambda^2 );

    % Fraunhofer distances (near-field breakpoint warnings)
    Dmax_horn = max(horn.a, horn.b);                      % largest physical dimension
    Rff_horn(k) = 2*(Dmax_horn^2)/lambda;
    Rff_dish(k) = 2*(dish.D^2)/lambda;
end

%% 4) Total link loss (including Tx/Rx gains) vs R
% Goubau beam-collection efficiency: eta_b = 1 - exp(-tau^2),
% tau^2 = Ae_t*A_rect/(lambda*R)^2 with Ae_t = Gt*lambda^2/(4*pi).
% Far field (tau << 1): eta_rect*eta_b = Gt*Gr*(lambda/(4*pi*R))^2, i.e. exactly
% L_total = FSPL + L_atm - (Gt + Gr). Near field: eta_b -> 1, so Pr <= eta_rect*Pt.
% (-expm1(-x) is used instead of 1-exp(-x) for accuracy at small tau.)
lambda_vec = 3e8 ./ freqs;                                          % 1 x Nf
Ae_t  = @(Gt_dBi) 10.^(Gt_dBi/10) .* lambda_vec.^2 / (4*pi);        % effective Tx aperture [m^2]
tau2  = @(Gt_dBi) Ae_t(Gt_dBi) .* A_rect_m2 ./ (lambda_vec .* R).^2; % numel(R) x Nf
Lbeam = @(Gt_dBi) -10*log10( eta_rect * -expm1(-tau2(Gt_dBi)) );    % collection loss [dB]
% Isotropic radiator: share of the power falling on a rectenna disk of radius a,
% (1 - R/sqrt(R^2+a^2))/2, which tends to A_rect/(4*pi*R^2) (Friis) in the far field
% and to 1/2 (a half-space) at short range
a_rect = sqrt(A_rect_m2/pi);
s_rect = sqrt(R.^2 + a_rect^2);
Ltot_iso  = -10*log10( eta_rect * a_rect^2 ./ (2*s_rect.*(s_rect + R)) ) + L_atm_dB;
Ltot_horn = Lbeam(Gt_horn_dBi) + L_atm_dB;
Ltot_dish = Lbeam(Gt_dish_dBi) + L_atm_dB;

%% 5) Received power (dBW) for a selected frequency
kSel = selFreqIdx;
Pr_iso_dBW  = Pt_dBW - Ltot_iso(:,kSel);
Pr_horn_dBW = Pt_dBW - Ltot_horn(:,kSel);
Pr_dish_dBW = Pt_dBW - Ltot_dish(:,kSel);

%% 6) Plots
% Plot 1: Propagation loss only (FSPL + atmosphere), versus distance, for each frequency
figure('Name','Propagation Loss vs Distance'); 
for k=1:Nf
    loglog(R, 10.^( -(FSPL_dB(:,k) + L_atm_dB(k))/20 ), 'Color', freqColors(k,:), 'LineWidth', 1.5); hold on;   % |H| = 10^(-L/20)
end
grid on; xlabel('Distance R [m]'); ylabel('Linear gain factor (|H|)'); 
title(sprintf('Propagation magnitude |H| vs distance (FSPL + atmosphere: %s)', atmMode));
legend(arrayfun(@(ff) sprintf('f = %.3f GHz', ff/1e9), freqs, 'UniformOutput', false), 'Location','southwest');

% Alternatively, in dB:
figure('Name','Propagation Loss (dB) vs Distance'); 
for k=1:Nf
    semilogx(R, FSPL_dB(:,k) + L_atm_dB(k), 'Color', freqColors(k,:), 'LineWidth', 1.5); hold on;
end
grid on; xlabel('Distance R [m]'); ylabel('Loss [dB]');
title(sprintf('FSPL + Atmospheric Loss (mode: %s, %.1f km slab)', atmMode, atmThickness_km));
legend(arrayfun(@(ff) sprintf('f = %.3f GHz', ff/1e9), freqs, 'UniformOutput', false), 'Location','northwest');

% Plot 2: Total link loss including Tx/Rx gains, per antenna type, per frequency
figure('Name','Total Link Loss vs Distance');
tiledlayout(ceil(Nf/2),2,'Padding','compact','TileSpacing','compact');
for k=1:Nf
    nexttile; 
    semilogx(R, Ltot_iso(:,k),  '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5); hold on;
    semilogx(R, Ltot_horn(:,k), '--', 'Color', [0.1 0.6 0.9], 'LineWidth', 1.8);
    semilogx(R, Ltot_dish(:,k), '-.', 'Color', [0.9 0.3 0.2], 'LineWidth', 1.8);
    % Shade near-field (R < Rff) for horn and dish
    xL = xlim;
    xShade = logspace(log10(min(R)), log10(max(R)), 500);
    yShade = ylim;
    % Horn near-field
    xHornFF = Rff_horn(k);
    if xHornFF > min(R) && xHornFF < max(R)
        patch([min(R) min(R) xHornFF xHornFF], [yShade(1) yShade(2) yShade(2) yShade(1)], ...
              [0.8 0.9 1.0], 'FaceAlpha',0.1, 'EdgeColor','none'); 
        text(xHornFF, yShade(1)+0.05*(yShade(2)-yShade(1)), sprintf('Horn FF ~ %.0f m', xHornFF), ...
             'Rotation', 90, 'VerticalAlignment','bottom', 'Color',[0.1 0.4 0.8]);
    end
    % Dish near-field
    xDishFF = Rff_dish(k);
    if xDishFF > min(R) && xDishFF < max(R)
        patch([min(R) min(R) xDishFF xDishFF], [yShade(1) yShade(2) yShade(2) yShade(1)], ...
              [1.0 0.8 0.8], 'FaceAlpha',0.1, 'EdgeColor','none'); 
        text(xDishFF, yShade(1)+0.05*(yShade(2)-yShade(1)), sprintf('Dish FF ~ %.0f m', xDishFF), ...
             'Rotation', 90, 'VerticalAlignment','bottom', 'Color',[0.8 0.2 0.2]);
    end
    ylim(yShade);                                   % keep the shading full height
    grid on; 
    xlabel('Distance R [m]'); ylabel('Total link loss [dB]');
    title(sprintf('f = %.3f GHz | G_r from A_{rect}', freqs(k)/1e9));
    legend({'Tx isotropic','Tx horn','Tx dish','Horn near-field','Dish near-field'},'Location','northwest');
end

% Plot 3: Received power vs distance at selected frequency
figure('Name','Received Power vs Distance (selected frequency)');
semilogx(R, Pr_iso_dBW,  '-', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.8); hold on;
semilogx(R, Pr_horn_dBW, '--', 'Color', [0.1 0.6 0.9], 'LineWidth', 1.8);
semilogx(R, Pr_dish_dBW, '-.', 'Color', [0.9 0.3 0.2], 'LineWidth', 1.8);
grid on; xlabel('Distance R [m]'); ylabel('Received power [dBW]');
title(sprintf('Received power vs distance at f = %.3f GHz (Pt = %.1f dBW)', freqs(kSel)/1e9, Pt_dBW));
legend({'Tx isotropic','Tx horn','Tx dish'}, 'Location','northeast');

%% 7) Console summary for your chosen frequency
fprintf('==== Summary at f = %.3f GHz ====\n', freqs(kSel)/1e9);
fprintf('Tx gains: Gt_iso = %.1f dBi, Gt_horn = %.1f dBi, Gt_dish = %.1f dBi\n', ...
    Gt_iso_dBi(kSel), Gt_horn_dBi(kSel), Gt_dish_dBi(kSel));
fprintf('Rx rectenna gain: Gr_rect = %.1f dBi (A_rect=%.2e m^2, eta=%.2f)\n', Gr_rect_dBi(kSel), A_rect_m2, eta_rect);
fprintf('Atmospheric loss (mode=%s): L_atm = %.2f dB (%.1f km gas slab, %.1f km rain path)\n', ...
    atmMode, L_atm_dB(kSel), atmThickness_km, rainPath_km);
fprintf('Atmospheric loss at all frequencies [dB]: %s (f = %s GHz)\n', ...
    mat2str(round(L_atm_dB, 3)), mat2str(freqs/1e9));
fprintf('Fraunhofer distances: Horn ~ %.3g m, Dish ~ %.3g m\n', Rff_horn(kSel), Rff_dish(kSel));

%% ===== Helper: Gaseous specific attenuation (very simplified) =====
function alpha = specificAtten_dBperkm(f_Hz, mode)
% Crude approximation of gaseous (clear air) specific attenuation; rain is added
% separately (rainAtten_dBperkm). For rigorous work, use ITU-R P.676 (gaseous).
% - ~0.002-0.011 dB/km from 1 to 10 GHz, rising with frequency; strong oxygen line
%   at ~60 GHz (not modelled)
    fGHz = f_Hz/1e9;
    % Base clear-air (very rough): a0 + a1*f limited below
    base = 0.001 + 0.001*fGHz;     % dB/km, ~0.003 at 2 GHz, ~0.006 at 5 GHz, ~0.011 at 10 GHz
    base = max(base, 0.001);       % floor
    if strcmpi(mode, 'vacuum')
        alpha = 0;
    else
        alpha = base;              % clear air (also present in rain)
    end
end

%% ===== Helper: Rain specific attenuation, ITU-R P.838-3 =====
function gamma = rainAtten_dBperkm(f_Hz, rainRate_mmh)
% Specific attenuation gamma = k*R^alpha [dB/km] for rain rate R [mm/h], with the
% ITU-R P.838-3 coefficients for circular polarisation (mean of horizontal and
% vertical). P.838-3 is specified from 1 to 1000 GHz; below 1 GHz the fit is
% extrapolated (rain loss is negligible there).
    if rainRate_mmh <= 0
        gamma = 0;
        return
    end
    x = log10(f_Hz/1e9);
    % k: rows a, b, c (4 terms); then m_k, c_k
    kH = [-5.33980 -0.35351 -0.23789 -0.94158; -0.10008 1.26970 0.86036 0.64552; 1.13098 0.45400 0.15354 0.16817];
    kV = [-3.80595 -3.44965 -0.39902 0.50167; 0.56934 -0.22911 0.73042 1.07319; 0.81061 0.51059 0.11899 0.27195];
    % alpha: rows a, b, c (5 terms); then m_alpha, c_alpha
    aH = [-0.14318 0.29591 0.32177 -5.37610 16.1721; 1.82442 0.77564 0.63773 -0.96230 -3.29980; -0.55187 0.19822 0.13164 1.47828 3.43990];
    aV = [-0.07771 0.56727 -0.20238 -48.2991 48.5833; 2.33840 0.95545 1.14520 0.791669 0.791459; -0.76284 0.54039 0.26809 0.116226 0.116479];
    fit = @(C, m, c0) sum(C(1,:).*exp(-((x - C(2,:))./C(3,:)).^2)) + m*x + c0;
    k_H = 10^fit(kH, -0.18961, 0.71147);
    k_V = 10^fit(kV, -0.16398, 0.63297);
    a_H = fit(aH, 0.67849, -1.95537);
    a_V = fit(aV, -0.053739, 0.83433);
    k = (k_H + k_V)/2;                          % circular polarisation (tau = 45 deg)
    a = (k_H*a_H + k_V*a_V)/(2*k);
    gamma = k * rainRate_mmh^a;
end
