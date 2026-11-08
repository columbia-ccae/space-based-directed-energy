% advanced_solar_mj_sq_fresnel.m
% Shockley-Queisser efficiency vs bandgap under AM0, Fresnel and cosine losses, and 2-
% and 3-junction bandgap optimisation by grid search.
% From the authors' Word document "Advanced Solar Cell Matlab Model for Space PV.docx".
% Revised October 2026: J0 integrated above the bandgap; loop variable no longer c.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 4 figures and a console summary.

clear; close all; clc;

%% Physical constants
h = 6.62607015e-34;      % Planck constant [J s]
c = 299792458;           % speed of light [m/s]
kB = 1.380649e-23;       % Boltzmann constant [J/K]
q = 1.602176634e-19;     % elementary charge [C]
eV_to_J = q;

% Sun / geometry
T_sun = 5778;            % K
R_sun = 6.957e8;         % m
d_au = 1.495978707e11;   % m
S0 = 1361;               % W/m^2 (solar constant)

% Cell emission temperature (device temperature)
T_cell = 300;            % K (use 300 K for SQ emission)

% wavelength grid (m)
lambda_min = 0.2e-6;     % 200 nm
lambda_max = 4.0e-6;     % 4000 nm
N_lambda = 8000;
lambda = linspace(lambda_min, lambda_max, N_lambda);
dl = lambda(2)-lambda(1);

%% Spectral irradiance at 1 AU (blackbody Sun approximation)
B_lambda = (2*h*c^2) ./ (lambda.^5 .* (exp(h*c./(lambda*kB*T_sun)) - 1)); % W/m^2/sr/m
E_lambda = pi * B_lambda * (R_sun/d_au)^2; % W/m^2/m
% spectral photon flux (photons/s/m^2 per meter)
phi_lambda = E_lambda .* lambda ./ (h*c);

% Check integrated irradiance
S0_calc = trapz(lambda, E_lambda);
fprintf('Solar constant approx from BB: %.1f W/m^2 (target %.0f W/m^2)\n', S0_calc, S0);

%% Helper functions (nested lambdas)
% Photon flux above bandgap Eg (in eV) per area [ph/s/m^2]
photon_flux_above = @(Eg_eV) trapz(lambda(lambda <= (h*c/(Eg_eV*eV_to_J))), phi_lambda(lambda <= (h*c/(Eg_eV*eV_to_J))));

% Spectral radiance of cell (emission) (W/m^2/m) using blackbody at T_cell
Bcell_lambda = (2*h*c^2) ./ (lambda.^5 .* (exp(h*c./(lambda*kB*T_cell)) - 1)); % W/m^2/sr/m
Ecell_lambda = pi * Bcell_lambda; % W/m^2/m
% photon emission flux of cell above Eg (photons/s/m^2)
cell_emission_ph_flux_above = @(Eg_eV) trapz(lambda(lambda <= (h*c/(Eg_eV*eV_to_J))), (Ecell_lambda(lambda <= (h*c/(Eg_eV*eV_to_J))).*lambda(lambda <= (h*c/(Eg_eV*eV_to_J)))) ./ (h*c) );

% J0 approximation: radiative saturation current density [A/m^2]
J0_radiative = @(Eg_eV) q * cell_emission_ph_flux_above(Eg_eV);

% SQ Jsc: short-circuit current density [A/m^2]
Jsc_SQ = @(Eg_eV) q * photon_flux_above(Eg_eV);

% Voc from detailed balance: Voc = (kT/q) * ln(Jsc/J0 + 1)
Voc_SQ = @(Eg_eV) (kB*T_cell/q) * log( max(Jsc_SQ(Eg_eV) ./ max(J0_radiative(Eg_eV),1e-50), 1e-50) + 1 );

% Fill factor approximation from normalized Voc (v = q*Voc/(kT)) using Green function approximation
FF_from_Voc = @(Voc) arrayfun(@(V) ...
    (V - log(V + 0.72)) / (V + 1), (q*Voc/(kB*T_cell)) );

% SQ efficiency (ideal radiative limit with unity IQE)
SQ_efficiency = @(Eg_eV) (Jsc_SQ(Eg_eV) .* Voc_SQ(Eg_eV) .* FF_from_Voc(Voc_SQ(Eg_eV))) ./ S0;

%% 1) Single-junction SQ sweep vs bandgap
Eg_vals = linspace(0.6, 2.2, 81); % eV
eta_sq = zeros(size(Eg_vals));
Jsc_vals = zeros(size(Eg_vals));
Voc_vals = zeros(size(Eg_vals));
FF_vals = zeros(size(Eg_vals));
Pout_vals = zeros(size(Eg_vals));

for i=1:numel(Eg_vals)
    Eg = Eg_vals(i);
    Jsc = Jsc_SQ(Eg);
    Voc = Voc_SQ(Eg);
    FF = FF_from_Voc(Voc);
    Pout = Jsc * Voc * FF;
    eta = Pout / S0;
    Jsc_vals(i)=Jsc; Voc_vals(i)=Voc; FF_vals(i)=FF; Pout_vals(i)=Pout; eta_sq(i)=eta;
end

figure('Name','SQ Efficiency vs Bandgap');
subplot(2,1,1);
plot(Eg_vals, eta_sq*100,'LineWidth',2); grid on;
xlabel('Bandgap E_g (eV)'); ylabel('SQ Efficiency (%)'); title('Shockley-Queisser (ideal) efficiency vs E_g');

subplot(2,2,3);
plot(Eg_vals, Jsc_vals,'LineWidth',1.5); grid on; xlabel('E_g (eV)'); ylabel('J_{sc} (A/m^2)');
subplot(2,2,4);
plot(Eg_vals, Voc_vals,'LineWidth',1.5); grid on; xlabel('E_g (eV)'); ylabel('V_{oc} (V)');

% Display SQ optimum
[eta_max, idx_max] = max(eta_sq);
fprintf('SQ peak efficiency ~ %.2f%% at E_g = %.3f eV\n', eta_max*100, Eg_vals(idx_max));

%% 2) Fresnel reflectance vs incidence angle (uncoated surface)
% refractive index of cover (typical glass/SiO2 or AR coated substrate)
n1 = 1.0;           % vacuum
n2 = 1.5;           % substrate refractive index (adjustable)

beta_deg = linspace(0,85,86);
beta_rad = deg2rad(beta_deg);
R_unpol = zeros(size(beta_rad));

for j=1:length(beta_rad)
    th_i = beta_rad(j);
    % Snell
    sin_t = (n1/n2)*sin(th_i);
    if abs(sin_t) > 1
        % total internal reflection won't occur for n2>n1 for external incidence
        cos_t = 0;
    else
        cos_t = sqrt(1 - sin_t.^2);
    end
    cos_i = cos(th_i);
    % Fresnel Rs & Rp
    Rs = ((n1*cos_i - n2*cos_t) / (n1*cos_i + n2*cos_t)).^2;
    Rp = ((n1*cos_t - n2*cos_i) / (n1*cos_t + n2*cos_i)).^2;
    R_unpol(j) = 0.5*(Rs + Rp);
end

figure('Name','Fresnel Reflectance & Cosine Losses','Units','normalized','Position',[0.1 0.1 0.8 0.5]);
subplot(1,2,1);
plot(beta_deg, R_unpol*100, 'LineWidth',2); grid on; xlabel('Incidence angle \beta (deg)'); ylabel('Reflectance (%)');
title('Unpolarized Fresnel reflectance');   % n2 is given in the book's caption

subplot(1,2,2);
plot(beta_deg, cos(beta_rad), 'r-', 'LineWidth',2); grid on; xlabel('Incidence angle \beta (deg)'); ylabel('cos(\beta)');
title('Cosine projection loss');

%% 3) Single-junction cell power vs angle with Fresnel
% Choose a practical bandgap (GaAs ~1.42 eV, Si ~1.12 eV)
cells = {'Si', 1.12; 'GaAs', 1.42; 'Perovskite', 1.60};
figure('Name','Power vs Angle with Fresnel');
hold on; grid on;
styles = {'-', '--', ':'};   % Si and GaAs nearly coincide in this ideal model
for ic=1:size(cells,1)
    Egc = cells{ic,2};
    % baseline Jsc at normal (from BB spectrum)
    Jsc0 = Jsc_SQ(Egc); Voc0 = Voc_SQ(Egc); FF0 = FF_from_Voc(Voc0);
    P0 = Jsc0 * Voc0 * FF0;
    Pangle = zeros(size(beta_rad));
    for j=1:length(beta_rad)
        cosb = max(0, cos(beta_rad(j)));
        R = R_unpol(j);
        trans_factor = (1 - R); % transmitted fraction into cell (ignores internal absorption profile)
        % approximate photon flux scaling
        Pangle(j) = P0 * cosb * trans_factor;
    end
    plot(beta_deg, Pangle, styles{mod(ic-1,3)+1}, 'LineWidth', 1.8, 'DisplayName', cells{ic,1});
end
xlabel('Incidence angle \beta (deg)'); ylabel('Output power density (W/m^2)');
title('Output power vs incidence angle (cosine + Fresnel)'); legend('Location','best');

%% 4) Multi-junction optimization (2-junction via grid search)
disp('Starting 2-junction grid search (this may take a few seconds)...');
Eg_top_grid = linspace(1.2,2.0,41);   % eV (top, larger Eg)
Eg_bot_grid = linspace(0.6,1.4,41);   % eV (bottom, smaller Eg)

best2 = struct('eta',0,'Eg_top',0,'Eg_bot',0,'Jmatch',0,'Voc_total',0,'Pout',0);
count=0;
for i = 1:length(Eg_top_grid)
    for j = 1:length(Eg_bot_grid)
        Eg_top = Eg_top_grid(i);
        Eg_bot = Eg_bot_grid(j);
        if Eg_top <= Eg_bot
            continue;
        end
        % wavelengths (thresholds)
        lambda_top = h*c / (Eg_top*eV_to_J);
        lambda_bot = h*c / (Eg_bot*eV_to_J);
        % photon currents (per m^2)
        % top current collects photons with lambda <= lambda_top
        phi_top = trapz(lambda(lambda <= lambda_top), phi_lambda(lambda <= lambda_top));
        J_top = q * phi_top;
        % bottom current collects photons between lambda_top and lambda_bot
        idx_bot = (lambda > lambda_top) & (lambda <= lambda_bot);
        phi_bot = trapz(lambda(idx_bot), phi_lambda(idx_bot));
        J_bot = q * phi_bot;
        % series current = min(J_top, J_bot)
        J_series = min(J_top, J_bot);
        if J_series <= 0
            continue;
        end
        % Voc per junction (approx using SQ J0 computed at T_cell)
        Voc_top = Voc_SQ(Eg_top); Voc_bot = Voc_SQ(Eg_bot);
        Voc_total = Voc_top + Voc_bot;
        % FF approx using total Voc_norm
        FF_total = FF_from_Voc(Voc_total / 1); % Voc_total used directly (function renormalizes)
        P_out = J_series * Voc_total * FF_total; % W/m^2
        eta = P_out / S0;
        if eta > best2.eta
            best2.eta = eta;
            best2.Eg_top = Eg_top;
            best2.Eg_bot = Eg_bot;
            best2.Jmatch = J_series;
            best2.Voc_total = Voc_total;
            best2.Pout = P_out;
        end
    end
end

fprintf('2-junction best approx efficiency = %.2f%% (Eg_top=%.3f eV, Eg_bot=%.3f eV)\n', best2.eta*100, best2.Eg_top, best2.Eg_bot);

%% 5) Multi-junction optimization (3-junction via grid search coarse)
disp('Starting coarse 3-junction grid search (may take longer)...');
Eg_top_vals = linspace(1.6,2.2,16);
Eg_mid_vals = linspace(1.1,1.6,16);
Eg_bot_vals = linspace(0.6,1.1,16);

best3 = struct('eta',0,'Eg_top',0,'Eg_mid',0,'Eg_bot',0,'Jmatch',0,'Voc_total',0,'Pout',0);
for i=1:length(Eg_top_vals)
    for j=1:length(Eg_mid_vals)
        for k=1:length(Eg_bot_vals)
            Eg_top = Eg_top_vals(i); Eg_mid = Eg_mid_vals(j); Eg_bot = Eg_bot_vals(k);
            if ~(Eg_top > Eg_mid && Eg_mid > Eg_bot)
                continue;
            end
            lambda_top = h*c/(Eg_top*eV_to_J);
            lambda_mid = h*c/(Eg_mid*eV_to_J);
            lambda_bot = h*c/(Eg_bot*eV_to_J);
            % currents per subcell
            phi_top = trapz(lambda(lambda <= lambda_top), phi_lambda(lambda <= lambda_top));
            J_top = q * phi_top;
            phi_mid = trapz(lambda(lambda > lambda_top & lambda <= lambda_mid), phi_lambda(lambda > lambda_top & lambda <= lambda_mid));
            J_mid = q * phi_mid;
            phi_bot = trapz(lambda(lambda > lambda_mid & lambda <= lambda_bot), phi_lambda(lambda > lambda_mid & lambda <= lambda_bot));
            J_bot = q * phi_bot;
            J_series = min([J_top, J_mid, J_bot]);
            if J_series <= 0
                continue;
            end
            Voc_top = Voc_SQ(Eg_top); Voc_mid = Voc_SQ(Eg_mid); Voc_bot = Voc_SQ(Eg_bot);
            Voc_total = Voc_top + Voc_mid + Voc_bot;
            FF_total = FF_from_Voc(Voc_total);
            P_out = J_series * Voc_total * FF_total;
            eta = P_out / S0;
            if eta > best3.eta
                best3.eta = eta;
                best3.Eg_top = Eg_top; best3.Eg_mid = Eg_mid; best3.Eg_bot = Eg_bot;
                best3.Jmatch = J_series; best3.Pout = P_out; best3.Voc_total = Voc_total;
            end
        end
    end
end

fprintf('3-junction coarse best approx efficiency = %.2f%% (Eg=[%.3f, %.3f, %.3f] eV)\n', best3.eta*100, best3.Eg_top, best3.Eg_mid, best3.Eg_bot);

%% 6) Present results summary & plots for MJ optimums
figure('Name','MJ Optimal Results');
subplot(1,2,1);
bar([best2.eta*100, best3.eta*100]);
set(gca, 'XTickLabel', {'2-junction','3-junction'});
ylabel('Approx Efficiency (%)'); title('Approx MJ Optimum Efficiencies');

subplot(1,2,2);
text(0.1,0.8,sprintf('2J: %.2f%% @ (%.3f, %.3f) eV\nPout = %.1f W/m^2\nVoc_total = %.3f V', best2.eta*100, best2.Eg_top, best2.Eg_bot, best2.Pout, best2.Voc_total),'FontSize',10);
text(0.1,0.4,sprintf('3J: %.2f%% @ (%.3f, %.3f, %.3f) eV\nPout = %.1f W/m^2\nVoc_total = %.3f V', best3.eta*100, best3.Eg_top, best3.Eg_mid, best3.Eg_bot, best3.Pout, best3.Voc_total),'FontSize',10);
axis off;

%% Key takeaways printed
fprintf('\nKey takeaways:\n');
fprintf('- SQ single-junction peak ~ %.2f%% at E_g ~ %.3f eV (ideal detailed-balance result). \n', eta_max*100, Eg_vals(idx_max));
fprintf('- Fresnel reflectance + cosine projection reduce absolute delivered power with angle; anti-reflection coatings are critical for wide-angle performance.\n');
fprintf('- 2-J and 3-J MJ stacks yield significantly higher theoretical efficiencies (grid-search approx reported above). Real MJ devices approach these with careful design.\n');
fprintf('- Results are approximate: include real device IQE, optical losses, series/shunt resistances, and non-ideal coupling for production predictions.\n');
