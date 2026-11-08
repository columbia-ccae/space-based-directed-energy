%% SBSP_PV_Model_GaAs_Si_Perovskite.m - Solar cell comparison: efficiency, bandgap, incidence angle
% -----------------------------------------------------------
% This model compares Si, GaAs, and Perovskite single-junction solar cells
% under AM0 illumination (5778 K blackbody Sun at 1 AU), including angle-dependent cosine + Fresnel losses
% with illustrative device parameters.
% Cell parameters and spectral grid: pv_tech_parameters.m (shared with
% SBSP_PV_Comparison_Efficiency_Bandgap_IncidenceAngle.m, so both give practically the same results).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: cell parameters and spectral grid from pv_tech_parameters.m.
% Outputs: 2 figures and a console summary.

clear; clc; close all;

%% Physical constants
q  = 1.602176634e-19;       % C
h  = 6.62607015e-34;        % J*s
c  = 2.99792458e8;          % m/s
kB = 1.380649e-23;          % J/K
T_cell = 300;               % K
eV_to_J = q;

%% Solar constant (AM0)
S0 = 1361;                  % W/m2 (AM0 solar irradiance)

% Cell parameters and spectral grid (photon wavelength domain), shared with the comparison script
[tech, spec] = pv_tech_parameters();   % name | Eg(eV) | IQE | ERE | FF | AR_eff (illustrative)
lambda = linspace(spec.lambda_min, spec.lambda_max, spec.N); % 200 nm to 4000 nm

% AM0 spectrum approximated by a 5778 K blackbody Sun at 1 AU
T_sun = 5778; R_sun = 6.957e8; d_au = 1.495978707e11;   % K, m, m
E_lambda = pi*(2*h*c^2)./(lambda.^5.*(exp(h*c./(lambda*kB*T_sun)) - 1))*(R_sun/d_au)^2; % W/(m^2 m)
phi_lambda = E_lambda .* lambda/(h*c);                 % photons/(s m^2 m)
fprintf('AM0 irradiance from blackbody model: %.1f W/m^2 (S0 = %.0f W/m^2)\n', trapz(lambda, E_lambda), S0);

%% Fresnel reflection model (unpolarized)
% Refractive index of cover glass (n=1.5)
n1 = 1.0; n2 = 1.5;
beta_deg = linspace(0, 85, 100);
beta_rad = deg2rad(beta_deg);
R_fresnel_unpol = zeros(size(beta_rad));

for i = 1:length(beta_rad)
    th1 = beta_rad(i);
    th2 = asin(n1/n2 * sin(th1));
    Rs = ((n1*cos(th1) - n2*cos(th2)) / (n1*cos(th1) + n2*cos(th2)))^2;
    Rp = ((n1*cos(th2) - n2*cos(th1)) / (n1*cos(th2) + n2*cos(th1)))^2;
    R_fresnel_unpol(i) = 0.5*(Rs + Rp);
end

%% Initialize results
Pout_beta = zeros(length(beta_rad), size(tech,1));
eta_beta  = zeros(length(beta_rad), size(tech,1));

%% Loop over each technology
for t = 1:size(tech,1)
    name = tech{t,1};
    Eg_eV = tech{t,2};
    Eg = Eg_eV * eV_to_J;
    IQE = tech{t,3};
    ERE = tech{t,4};
    FF_emp = tech{t,5};
    AR_eff = tech{t,6};

    % Compute radiative J0
    J0_rad = compute_J0_rad(Eg_eV);
    J0_real = J0_rad / max(ERE,1e-12);

    % Absorption cutoff
    idx = (lambda <= h*c/Eg);
    phi_above = trapz(lambda(idx), phi_lambda(idx));

    % Normal incidence Jsc
    Jsc0 = q * phi_above * IQE; % A/m2

    for ii = 1:length(beta_rad)
        cosb = max(0, cos(beta_rad(ii)));
        Rf = R_fresnel_unpol(ii);
        R_effective = Rf * (1 - AR_eff); % improved AR coating
        trans = (1 - R_effective);

        % Jsc with angle + cosine loss
        Jsc = Jsc0 * trans * cosb;

        % Voc from diode equation
        Voc = (kB*T_cell/q) * log(Jsc / max(J0_real,1e-60) + 1);
        % Voc cannot be negative
        if Voc < 0
            Voc = 0;
        end

        % Power output
        Pout_beta(ii,t) = Jsc * Voc * FF_emp; % W/m2
        eta_beta(ii,t)  = Pout_beta(ii,t) / (S0 * cosb + 1e-12);
    end
end

%% Plot results
figure;
for t = 1:size(tech,1)
    plot(beta_deg, Pout_beta(:,t), 'LineWidth', 2, 'DisplayName', tech{t,1});
    hold on;
end
xlabel('Incidence angle \beta (deg)');
ylabel('Output power density (W/m^2)');
title('Output power vs incidence angle (cosine + Fresnel + tech parameters)');
legend('Location','northeast'); grid on;

%% Efficiency vs angle
figure;
for t = 1:size(tech,1)
    plot(beta_deg, eta_beta(:,t)*100, 'LineWidth', 2, 'DisplayName', tech{t,1});
    hold on;
end
xlabel('Incidence angle \beta (deg)');
ylabel('Efficiency (% of AM0)');
title('Relative solar conversion efficiency vs incidence angle');
legend('Location','northeast'); grid on;

%% Key results at normal incidence (computed)
[~, order] = sort(Pout_beta(1,:), 'descend');
fprintf('\n--- Key results at normal incidence ---\n');
for t = order
    fprintf(' %-10s: Pout = %6.1f W/m^2, efficiency = %5.2f %%\n', tech{t,1}, Pout_beta(1,t), eta_beta(1,t)*100);
end
fprintf(' Ranking by output power: %s\n', strjoin(tech(order,1)', ' > '));
% Neighbours closer than 1 percentage point: within the uncertainty of the
% illustrative cell parameters (see pv_tech_parameters.m), so their order is not significant
eff0 = 100*eta_beta(1,order);
for k = find(-diff(eff0) < 1)
    fprintf('   %s and %s differ by only %.2f percentage points: within the uncertainty of\n', ...
        tech{order(k),1}, tech{order(k+1),1}, eff0(k) - eff0(k+1));
    fprintf('   the illustrative cell parameters, so their order is not significant.\n');
end
[~, i60] = min(abs(beta_deg - 60));
fprintf(' At %.0f deg incidence, output is %.0f %% of the normal-incidence value (cosine + Fresnel).\n', ...
    beta_deg(i60), 100*mean(Pout_beta(i60,:)./Pout_beta(1,:)));
fprintf('----------------------\n');

%% Local function: radiative saturation current
function J0_rad = compute_J0_rad(Eg_eV)
    % Radiative limit J0 (Wurfel formulation)
    % J0 = q*(2*pi/(h^3*c^2)) * int_Eg^4eV E^2/(exp(E/kT)-1) dE (hemispherical emission)
    q  = 1.602176634e-19;
    h  = 6.62607015e-34;
    c  = 2.99792458e8;
    kB = 1.380649e-23;
    T  = 300;
    E  = linspace(Eg_eV*q, 4*q, 2000);
    J0_rad = q*2*pi/(h^3*c^2) * trapz(E, E.^2 ./ (exp(E/(kB*T)) - 1));
end
