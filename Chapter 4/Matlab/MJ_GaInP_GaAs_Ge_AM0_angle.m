% MJ_GaInP_GaAs_Ge_AM0_angle.m
% GaInP/GaAs/Ge triple-junction cell under AM0: subcell currents, current matching, Voc
% and output power vs incidence angle.
% Approximations: unity IQE, radiative J0, fill factor from the empirical Voc formula.
% From the authors' Word document "3 junction stack GaInP_GaAs_Ge AM0 response.docx".
% Revised October 2026: J0 integrated above the bandgap; Ge absorbs up to its cutoff.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 4 figures and a console summary.

clear; close all; clc;

%% --- Physical constants ---
h = 6.62607015e-34;     % Planck constant [J s]
c = 299792458;          % speed of light [m/s]
kB = 1.380649e-23;      % Boltzmann constant [J/K]
q = 1.602176634e-19;    % elementary charge [C]
eV_to_J = q;

% Sun & geometry
T_sun = 5778;           % Sun effective temperature [K]
R_sun = 6.957e8;        % Sun radius [m]
d_au = 1.495978707e11;  % Sun-Earth distance [m]
S0 = 1361;              % solar constant [W/m^2]

% Cell temp for emission
T_cell = 300;           % K

%% --- wavelength grid & AM0 spectral model (blackbody-based) ---
lambda_min = 0.2e-6;    % 200 nm
lambda_max = 4.0e-6;    % 4000 nm
N_lambda = 8000;
lambda = linspace(lambda_min, lambda_max, N_lambda); % m
dl = lambda(2) - lambda(1);

% Sun spectral radiance B_lambda and spectral irradiance E_lambda at 1 AU
B_lambda = (2*h*c^2) ./ (lambda.^5 .* (exp((h*c) ./ (lambda*kB*T_sun)) - 1)); % W/m^2/sr/m
E_lambda = pi * B_lambda * (R_sun / d_au)^2;   % W/m^2/m
% photon flux spectral density (photons / (s m^2 m))
phi_lambda = E_lambda .* lambda ./ (h*c);

% Check integrated irradiance sanity
S0_calc = trapz(lambda, E_lambda);
fprintf('AM0 approx from BB model: S0_calc = %.1f W/m^2 (target S0=%.0f W/m^2)\n', S0_calc, S0);

%% --- Define MJ stack (bandgaps in eV) ---
% Typical GaInP / GaAs / Ge bandgaps (approx)
Eg_top_eV = 1.86;   % GaInP
Eg_mid_eV = 1.42;   % GaAs
Eg_bot_eV = 0.67;   % Ge

% Convert to cutoff wavelengths
lambda_top_cut = (h*c) / (Eg_top_eV * eV_to_J);   % m
lambda_mid_cut = (h*c) / (Eg_mid_eV * eV_to_J);   % m
lambda_bot_cut = (h*c) / (Eg_bot_eV * eV_to_J);   % m

fprintf('Bandgap cut wavelengths (nm): top=%.0f nm, mid=%.0f nm, bot=%.0f nm\n', ...
    lambda_top_cut*1e9, lambda_mid_cut*1e9, lambda_bot_cut*1e9);

%% --- Radiative J0 calculation helper (detailed-balance radiative saturation) ---
% cell emission spectral radiance at T_cell
Bcell_lambda = (2*h*c^2) ./ (lambda.^5 .* (exp((h*c) ./ (lambda*kB*T_cell)) - 1)); % W/m^2/sr/m
Ecell_lambda = pi * Bcell_lambda; % W/m^2/m
% cell emission photon flux spectral density
phi_cell_emit = Ecell_lambda .* lambda ./ (h*c); % photons / (s m^2 m)

% Function to compute radiative J0 for bandgap Eg (J/m^2/s * q -> A/m^2)
compute_J0_rad = @(Eg_eV) q * trapz(lambda(lambda <= (h*c/(Eg_eV*eV_to_J))), phi_cell_emit(lambda <= (h*c/(Eg_eV*eV_to_J))));

% Jsc integrator for a given spectral range (lambda indices)
integrate_photons = @(lam_idx, reflect_factor, cos_factor) q * trapz(lambda(lam_idx), phi_lambda(lam_idx)) * reflect_factor * cos_factor;
% Note: reflect_factor = (1 - R_fresnel), cos_factor = cos(beta) for projection

%% --- Fresnel reflectance for uncoated surface (vacuum -> cover n2) ---
% We provide optional refractive index (n2). Set n2=1 if already AR-coated & ideal.
n1 = 1.0;  % vacuum
n2 = 1.5;  % cover refractive index (e.g., glass or AR-layer effective)
beta_deg = linspace(0,85,86);        % incidence angles to evaluate
beta_rad = deg2rad(beta_deg);
R_fresnel_unpol = zeros(size(beta_rad));

for ii = 1:length(beta_rad)
    th_i = beta_rad(ii);
    sin_t = (n1/n2) * sin(th_i);
    if abs(sin_t) > 1
        cos_t = 0; % beyond critical angle (not expected for n2>n1 external incidence)
    else
        cos_t = sqrt(1 - sin_t.^2);
    end
    cos_i = cos(th_i);
    Rs = ((n1*cos_i - n2*cos_t) ./ (n1*cos_i + n2*cos_t)).^2;
    Rp = ((n1*cos_t - n2*cos_i) ./ (n1*cos_t + n2*cos_i)).^2;
    R_fresnel_unpol(ii) = 0.5*(Rs + Rp);
end

%% --- Precompute radiative J0 for each junction (angle independent) ---
J0_top = compute_J0_rad(Eg_top_eV);
J0_mid = compute_J0_rad(Eg_mid_eV);
J0_bot = compute_J0_rad(Eg_bot_eV);
fprintf('Radiative J0 (A/m^2): top=%.3e, mid=%.3e, bot=%.3e\n', J0_top, J0_mid, J0_bot);

%% --- Angle sweep: compute Jsc per junction, series current, Voc, FF, Pout ---
T_cell_K = T_cell;
Voc_func = @(Jsc, J0) (kB * T_cell_K / q) .* log( max(Jsc ./ max(J0,1e-50), 1e-50) + 1 );
% FF approximation using normalized Voc v = q*Voc/(kT): FF ≈ (v - ln(v+0.72))/(v+1)
FF_from_Voc = @(Voc) arrayfun(@(V) (( (q*V/(kB*T_cell_K)) - log((q*V/(kB*T_cell_K)) + 0.72) ) ./ ((q*V/(kB*T_cell_K)) + 1 )), Voc);

P_out_vs_beta = zeros(size(beta_rad));
eta_vs_beta = zeros(size(beta_rad));
Jsc_top_arr = zeros(size(beta_rad));
Jsc_mid_arr = zeros(size(beta_rad));
Jsc_bot_arr = zeros(size(beta_rad));
J_series_arr = zeros(size(beta_rad));
Voc_top_arr = zeros(size(beta_rad));
Voc_mid_arr = zeros(size(beta_rad));
Voc_bot_arr = zeros(size(beta_rad));
Voc_total_arr = zeros(size(beta_rad));
FF_arr = zeros(size(beta_rad));

for ii = 1:length(beta_rad)
    cosb = max(0, cos(beta_rad(ii)));
    Rf = R_fresnel_unpol(ii);
    trans = (1 - Rf);  % fraction entering the stack
    
    % For MJ partitioning we assume:
    % - Top cell absorbs photons with lambda <= lambda_top_cut
    % - Middle absorbs lambda in (lambda_top_cut, lambda_mid_cut]
    % - Bottom absorbs lambda in (lambda_mid_cut, lambda_bot_cut]
    idx_top = lambda <= lambda_top_cut;
    idx_mid = (lambda > lambda_top_cut) & (lambda <= lambda_mid_cut);
    idx_bot = (lambda > lambda_mid_cut) & (lambda <= lambda_bot_cut);
    
    % Compute Jsc_i including reflection and cosine projection
    Jsc_top = integrate_photons(idx_top, trans, cosb);
    Jsc_mid = integrate_photons(idx_mid, trans, cosb);  % assumes top transmits nothing from shorter wavelengths (top absorbed them)
    Jsc_bot = integrate_photons(idx_bot, trans, cosb);
    
    % Save
    Jsc_top_arr(ii) = Jsc_top;
    Jsc_mid_arr(ii) = Jsc_mid;
    Jsc_bot_arr(ii) = Jsc_bot;
    
    % Series current is limited by the smallest Jsc
    J_series = min([Jsc_top, Jsc_mid, Jsc_bot]);
    J_series_arr(ii) = J_series;
    
    % Voc per junction using their Jsc and radiative J0
    Voc_top = Voc_func(Jsc_top, J0_top);
    Voc_mid = Voc_func(Jsc_mid, J0_mid);
    Voc_bot = Voc_func(Jsc_bot, J0_bot);
    Voc_top_arr(ii) = Voc_top; Voc_mid_arr(ii) = Voc_mid; Voc_bot_arr(ii) = Voc_bot;
    
    Voc_total = Voc_top + Voc_mid + Voc_bot;
    Voc_total_arr(ii) = Voc_total;
    
    % FF from total Voc approximation
    FF_val = FF_from_Voc(Voc_total);
    FF_arr(ii) = FF_val;
    
    % Power out approx
    Pout = J_series * Voc_total * FF_val;  % W/m^2
    P_out_vs_beta(ii) = Pout;
    eta_vs_beta(ii) = Pout / (S0 * cosb + 1e-12); % division safe; efficiency vs incident projected irradiance
end

%% --- Plots ---
figure('Name','AM0 Spectral Irradiance & Photon Flux','Units','normalized','Position',[0.05 0.55 0.9 0.4]);
subplot(1,2,1);
plot(lambda*1e9, E_lambda*1e-9, 'k','LineWidth',1.2); grid on;   % W/m^2/m -> W/m^2/nm
xlabel('Wavelength (nm)'); ylabel('Spectral irradiance (W/m^2/nm)');
title('AM0 spectral irradiance (BB approx)');

subplot(1,2,2);
plot(lambda*1e9, phi_lambda*1e-9*1e-18, 'b','LineWidth',1.0); grid on; % per m -> per nm, in 1e18
xlabel('Wavelength (nm)'); ylabel('Photon flux (10^{18} photons s^{-1} m^{-2} nm^{-1})');
title('Spectral photon flux at 1 AU');

figure('Name','Subcell J_{sc} contributions vs Angle','Units','normalized','Position',[0.05 0.05 0.42 0.4]);
plot(beta_deg, Jsc_top_arr, '-r','LineWidth',1.6); hold on;
plot(beta_deg, Jsc_mid_arr, '-g','LineWidth',1.6);
plot(beta_deg, Jsc_bot_arr, '-b','LineWidth',1.6);
xlabel('Incidence angle \beta (deg)'); ylabel('J_{sc} (A/m^2)');
title('Subcell J_{sc} vs incidence angle (cosine * transmittance)');
legend('GaInP top','GaAs mid','Ge bottom','Location','best'); grid on;

figure('Name','MJ Output & Efficiency vs Angle','Units','normalized','Position',[0.5 0.05 0.42 0.4]);
yyaxis left;
plot(beta_deg, P_out_vs_beta,'-k','LineWidth',1.8); ylabel('P_{out} (W/m^2)');
yyaxis right;
plot(beta_deg, eta_vs_beta*100,'-m','LineWidth',1.6); ylabel('Efficiency (%)');
xlabel('Incidence angle \beta (deg)');
title('MJ (GaInP/GaAs/Ge) output & efficiency vs angle'); grid on;
legend('P_{out}','\eta (%)','Location','southwest');

figure('Name','Fresnel reflectance & cos(\beta)','Units','normalized','Position',[0.05 0.05 0.42 0.25]);
plot(beta_deg, R_fresnel_unpol*100,'b-','LineWidth',1.6); hold on;
plot(beta_deg, cos(beta_rad)*100,'r--','LineWidth',1.4);
xlabel('Incidence angle \beta (deg)'); ylabel('Percent');
legend('Reflectance (%)','100*cos(\beta) (%)','Location','best'); grid on;
title('Reflectance vs Cosine projection');

%% --- Numeric summary for beta=0 ---
fprintf('\nSummary (normal incidence, beta=0):\n');
fprintf(' Jsc_top = %.1f A/m^2, Jsc_mid = %.1f A/m^2, Jsc_bot = %.1f A/m^2\n', Jsc_top_arr(1), Jsc_mid_arr(1), Jsc_bot_arr(1));
fprintf(' J_series = %.1f A/m^2\n', J_series_arr(1));
fprintf(' Voc_total = %.3f V (top=%.3f, mid=%.3f, bot=%.3f)\n', Voc_total_arr(1), Voc_top_arr(1), Voc_mid_arr(1), Voc_bot_arr(1));
fprintf(' FF ~ %.3f\n', FF_arr(1));
fprintf(' P_out (W/m^2) ~ %.1f W/m^2, Efficiency ~ %.2f %%\n', P_out_vs_beta(1), eta_vs_beta(1)*100);

%% --- Key takeaways (printed) ---
fprintf('\nKey takeaways (GaInP/GaAs/Ge MJ example):\n');
fprintf('- Series-limited current: MJ output is limited by the subcell with the smallest Jsc (current matching required).' );
fprintf('\n- Fresnel + cosine: angle reduces both available photons (cos) and coupling (reflectance); both lower P_out at oblique angles.\n');
fprintf('- MJ advantage: stacking bandgaps allows capturing more of the spectrum and higher Voc_total, increasing theoretical P_out vs single-junction.\n');
fprintf('- Real device factors: non-unity IQE, non-radiative J0, resistive losses, and AR coatings change absolute numbers; use measured IQE curves for highest fidelity.\n');
