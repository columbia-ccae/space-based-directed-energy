%% SBSP_PV_Comparison_Efficiency_Bandgap_IncidenceAngle.m
% Compares Si, GaAs and perovskite cells: AM0 blackbody spectrum, Fresnel+cosine, tech params,
% radiative J0 (detailed-balance), ERE scaling, IQE, AR, Voc, FF, Pout vs angle.
% Cell parameters and spectral grid: pv_tech_parameters.m (shared with
% SBSP_PV_Model_GaAs_Si_Perovskite.m, so both scripts give practically the same results).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: cell parameters and spectral grid from pv_tech_parameters.m.
% Outputs: 2 figures and a console summary.
clear; clc; close all;

%% physical constants
q   = 1.602176634e-19;    % C
h   = 6.62607015e-34;     % J*s
c   = 2.99792458e8;       % m/s
kB  = 1.380649e-23;       % J/K
T_sun = 5778;             % Sun effective temp (K)
T_cell = 300;             % cell temperature for emission (K)
R_sun = 6.957e8;          % m
d_au  = 1.495978707e11;   % m
S0    = 1361;             % W/m^2 (solar constant)
eV_to_J = q;

%% cell parameters and wavelength grid (m), shared with SBSP_PV_Model_GaAs_Si_Perovskite.m
[tech, spec] = pv_tech_parameters();   % name, Eg (eV), IQE, ERE, FF, AR_eff (illustrative)
lambda = linspace(spec.lambda_min, spec.lambda_max, spec.N)'; % column
dl = lambda(2) - lambda(1);

%% AM0 spectral irradiance (blackbody Sun -> irradiance at 1 AU)
% spectral radiance (W/m^2/sr/m)
B_lambda = (2*h*c^2) ./ (lambda.^5 .* (exp((h*c) ./ (lambda*kB*T_sun)) - 1));
% integrate over solar disk (approx) to get spectral irradiance at 1 AU
E_lambda = pi .* B_lambda .* (R_sun./d_au).^2;   % W / (m^2 * m)
% spectral photon flux (photons / (s m^2 m))
phi_lambda = E_lambda .* lambda ./ (h*c);        % photons / (s m^2 m)

% sanity: total irradiance
S0_calc = trapz(lambda, E_lambda);
fprintf('Computed AM0 irradiance from BB: %.1f W/m^2 (target %.0f W/m^2)\n', S0_calc, S0);

%% helper: integrate photon flux above bandgap Eg_eV (normal incidence)
photon_flux_above = @(Eg_eV) ...
    trapz(lambda(lambda <= (h*c/(Eg_eV*eV_to_J))), phi_lambda(lambda <= (h*c/(Eg_eV*eV_to_J))));

% helper: cell emission photon flux above Eg at T_cell (for radiative J0)
% emission spectral irradiance at T_cell: Ecell_lambda = pi * B_lambda(T_cell)
Bcell = (2*h*c^2) ./ (lambda.^5 .* (exp((h*c) ./ (lambda*kB*T_cell)) - 1));
Ecell_lambda = pi .* Bcell;   % W / (m^2 * m)
phi_cell_emit = Ecell_lambda .* lambda ./ (h*c);  % photons / (s m^2 m)

% radiative J0 (A/m^2) as q * integral of emitted photon flux above Eg
radiative_J0 = @(Eg_eV) q * trapz(lambda(lambda <= (h*c/(Eg_eV*eV_to_J))), phi_cell_emit(lambda <= (h*c/(Eg_eV*eV_to_J))));

%% Fresnel reflectance (unpolarized) for vacuum -> cover (n2)
n1 = 1.0; n2 = 1.5;                    % choose cover refractive index (tunable)
beta_deg = linspace(0,85,181);        % 0..85 deg
beta_rad = deg2rad(beta_deg);
R_fresnel = zeros(size(beta_rad));
for ii = 1:length(beta_rad)
    th1 = beta_rad(ii);
    % handle total internal (not applicable here since n1<n2)
    sin_t = (n1/n2)*sin(th1);
    if abs(sin_t) > 1
        cos_t = 0;
    else
        cos_t = sqrt(1 - sin_t.^2);
    end
    cos_i = cos(th1);
    Rs = ((n1*cos_i - n2*cos_t) / (n1*cos_i + n2*cos_t))^2;
    Rp = ((n1*cos_t - n2*cos_i) / (n1*cos_t + n2*cos_i))^2;
    R_fresnel(ii) = 0.5*(Rs + Rp);
end

%% technology parameters: from pv_tech_parameters.m (illustrative values; edit them there)
nTech = size(tech,1);

%% Precompute radiative J0 and nominal Jsc for normal incidence
J0_rad_vals = zeros(nTech,1);
Jsc_norm_vals = zeros(nTech,1);
for t = 1:nTech
    Eg_eV = tech{t,2};
    J0_rad_vals(t) = radiative_J0(Eg_eV);                          % A/m^2 (radiative)
    phi_above = photon_flux_above(tech{t,2});                      % photons/s/m^2
    Jsc_norm_vals(t) = q * phi_above * tech{t,3};                  % IQE applied
end

fprintf('\nTech Jsc_norm (A/m^2) and radiative J0 (A/m^2):\n');
for t=1:nTech
    fprintf(' %s: Jsc_norm=%.1f A/m^2, J0_rad=%.3e A/m^2\n', tech{t,1}, Jsc_norm_vals(t), J0_rad_vals(t));
end

%% Angle sweep: compute Jsc (angle+Fresnel+AR), J0_real (ERE), Voc, FF, Pout
Pout_vs_beta = zeros(length(beta_rad), nTech);
eta_vs_beta  = zeros(length(beta_rad), nTech);

for t=1:nTech
    name = tech{t,1};
    Eg_eV = tech{t,2};
    IQE = tech{t,3};
    ERE = tech{t,4};
    FF = tech{t,5};
    AR_eff = tech{t,6};
    % radiative J0 and scaled real J0 (non-radiative losses)
    J0_rad = J0_rad_vals(t);
    J0_real = J0_rad / max(ERE, 1e-12);  % if ERE small -> J0_real large, Voc lowered
    % Integrate spectral photon flux above Eg once (normal) - we've done Jsc_norm
    Jsc0 = Jsc_norm_vals(t); % A/m^2 at normal incidence with IQE already applied

    % angle loop
    for ii = 1:length(beta_rad)
        cosb = max(0, cos(beta_rad(ii)));
        Rf = R_fresnel(ii);
        R_eff = Rf * (1 - AR_eff);   % residual reflectance after AR stack (empirical)
        trans_factor = (1 - R_eff);

        % angle-dependent Jsc: Jsc = Jsc0 * cosb * trans_factor
        Jsc = Jsc0 * cosb * trans_factor;
        % ensure positivity
        Jsc = max(Jsc, 0);

        % Voc by detailed-balance diode eqn (approx): Voc = (kT/q) * ln(Jsc/J0 + 1)
        Voc = (kB*T_cell/q) * log( max(Jsc / max(J0_real,1e-60), 1e-60) + 1);

        % Pout
        Pout = Jsc * Voc * FF;
        Pout_vs_beta(ii,t) = Pout;
        % incoming projected irradiance = S0 * cosb
        S_in = S0 * cosb;
        eta_vs_beta(ii,t) = Pout / max(S_in, 1e-12);
    end
end

%% Plot Output power vs incidence angle
figure('Name','Output power vs incidence angle (corrected)','Units','normalized','Position',[0.1 0.15 0.6 0.6]);
colors = lines(nTech);
for t=1:nTech
    plot(beta_deg, Pout_vs_beta(:,t), 'LineWidth',2, 'Color', colors(t,:), 'DisplayName', tech{t,1}); hold on;
end
xlabel('Incidence angle \beta (deg)');
ylabel('Output power density P_{out} (W/m^2)');
title('Output power vs incidence angle (AM0, Fresnel+cosine, tech params)');
legend('Location','northeast'); grid on;

%% Plot efficiency vs angle
figure('Name','Efficiency vs incidence angle (corrected)','Units','normalized','Position',[0.72 0.15 0.4 0.4]);
for t=1:nTech
    plot(beta_deg, eta_vs_beta(:,t)*100, 'LineWidth',2, 'Color', colors(t,:), 'DisplayName', tech{t,1}); hold on;
end
xlabel('Incidence angle \beta (deg)');
ylabel('Conversion efficiency (%)');
title('Efficiency vs incidence angle (AM0 projected)');
legend('Location','northeast'); grid on;

%% Print normal-incidence summary
fprintf('\nNormal-incidence summary (beta=0):\n');
for t=1:nTech
    fprintf(' %s: Jsc0=%.1f A/m^2, J0_rad=%.3e, J0_real=%.3e, Voc(0)=%.3f V, Pout0=%.1f W/m^2, Eff0=%.2f%%\n', ...
        tech{t,1}, Jsc_norm_vals(t), J0_rad_vals(t), J0_rad_vals(t)/max(tech{t,4},1e-12), ...
        (kB*T_cell/q)*log(max(Jsc_norm_vals(t)/(max(J0_rad_vals(t)/max(tech{t,4},1e-12),1e-60)),1e-60)+1), ...
        Pout_vs_beta(1,t), eta_vs_beta(1,t)*100);
end
