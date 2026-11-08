% battery_thrust_plots_toolbox_free.m
% Black-box battery energetic -> expelled mass -> impulse/thrust/delta-v
% Toolbox-free version (uses only base MATLAB functions)
% dir_frac (Beta(2,1) samples) acts on the momentum, like a plume-divergence factor:
% impulse ~ dir_frac. Revised October 2026.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 8.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 6 figures and a console summary.
clear; close all; clc;

%% -------------------------
% Base parameters (editable)
m_sat    = 100;          % satellite mass [kg]
m_batt   = 0.50;         % battery mass involved [kg]
E_density= 700e3;        % battery specific energy [J/kg] (e.g., 700 kJ/kg)
t_event0 = 0.1;          % nominal event duration [s]

% Nominal values of the uncertain parameters (swept and sampled in the Monte Carlo below)
f_release0 = 0.5;        % fraction of stored energy released
f_gas0     = 0.2;        % fraction of batt mass expelled as gas/plume
eta0       = 0.05;       % fraction of released energy -> directed kinetic
dir_frac0  = 0.5;        % directionality: momentum-weighted mean cosine between the gas velocity
                         % and the thrust axis (1: all along the axis, 0: isotropic); impulse ~ dir_frac

%% Helper function (inline)
compute_outputs = @(m_sat,m_batt,E_density,f_release,f_gas,eta,dir_frac,t_event) ...
    compute_blackbox(m_sat,m_batt,E_density,f_release,f_gas,eta,dir_frac,t_event);

%% Quick single-run printout (nominal)
out_nom = compute_outputs(m_sat,m_batt,E_density,f_release0,f_gas0,eta0,dir_frac0,t_event0);
fprintf('Nominal run:\n  E_release=%.0f J, m_expelled=%.4f kg, v_e=%.1f m/s, I=%.3f N*s, F_avg=%.3f N, dV=%.6f m/s\n\n',...
    out_nom.E_release, out_nom.m_expelled, out_nom.v_e, out_nom.I, out_nom.F_avg, out_nom.delta_v);

%% -------------------------
% 1) Contour: Delta-v as function of eta and dir_frac (with fixed others)
eta_vec = linspace(1e-3,0.20,150);       % 0.1% -> 20%
dir_vec = linspace(0,1,150);
[ETA, DIR] = meshgrid(eta_vec, dir_vec);
DV = zeros(size(ETA));
for i=1:numel(ETA)
    tmp = compute_outputs(m_sat,m_batt,E_density,f_release0,f_gas0,ETA(i),DIR(i),t_event0);
    DV(i) = tmp.delta_v;
end

figure('Name','Delta-v vs eta & directionality','NumberTitle','off','Position',[100 100 900 500]);
contourf(ETA,DIR,DV,40,'LineColor','none');
colorbar; xlabel('\eta (fraction of E_{release} -> directed KE)'); ylabel('dir\_frac (directionality)');
title('Single-impulse \Deltav (m/s) as function of \eta and directionality');
set(gca,'XScale','linear');

%% -------------------------
% 2) Impulse & v_e vs expelled mass fraction f_gas
f_gas_vec = linspace(0.01,0.5,200); % 0.01 -> 50% of battery mass
v_e_vec = zeros(size(f_gas_vec));
I_vec = zeros(size(f_gas_vec));
for k=1:length(f_gas_vec)
    tmp = compute_outputs(m_sat,m_batt,E_density,f_release0,f_gas_vec(k),eta0,dir_frac0,t_event0);
    v_e_vec(k) = tmp.v_e;
    I_vec(k)   = tmp.I;
end

figure('Name','Exhaust velocity and Impulse vs f\_gas','NumberTitle','off','Position',[120 120 900 450]);
subplot(1,2,1);
plot(f_gas_vec, v_e_vec, 'LineWidth',1.2); xlabel('f\_gas (fraction of battery mass expelled)'); ylabel('v_e (m/s)');
title({'Effective exhaust velocity v_e', '(along the thrust axis)'}); grid on;
subplot(1,2,2);
plot(f_gas_vec, I_vec, 'LineWidth',1.2); xlabel('f\_gas'); ylabel('Impulse I (N*s)');
title('Impulse vs expelled mass fraction'); grid on;

%% -------------------------
% 3) Average thrust vs event duration (for given impulse)
t_vec = logspace(-3,1,200); % 1 ms -> 10 s
Fvec = out_nom.I ./ t_vec;

figure('Name','Average Thrust vs Event Duration','NumberTitle','off','Position',[140 140 700 450]);
loglog(t_vec, Fvec, 'LineWidth',1.2);
xlabel('Event duration (s)'); ylabel('Average thrust F_{avg} (N)');
title('Average thrust vs event duration (I fixed to nominal)'); grid on;

%% -------------------------
% 4) Monte Carlo uncertainty sweep -> distribution of delta-v (and impulse)
Nmc = 10000;
rng(0,'twister');

% Toolbox-free random sampling (use rand and randn only)
randn_safe = @(sz) randn(sz);   % normal(0,1)
rand_safe  = @(sz) rand(sz);    % uniform(0,1)

% Sample uncertain parameters (toolbox-free)
f_release_mc = max(0,min(1, 0.5 + 0.15 * randn_safe([Nmc,1])));    % normal ~ N(0.5,0.15)
f_gas_mc     = max(0,min(1, 0.15 + 0.07 * randn_safe([Nmc,1])));   % normal ~ N(0.15,0.07)
eta_mc       = max(1e-6, 0.03 + 0.02 * randn_safe([Nmc,1]));       % normal ~ N(0.03,0.02)
% dir_frac: square root of a uniform variate, i.e. Beta(2,1) (pdf 2x on [0,1], mean 2/3),
% skewed towards well-directed events
dir_mc       = sqrt(rand_safe([Nmc,1]));                            % Beta(2,1)
m_batt_mc    = max(0.01, m_batt .* (1 + 0.15 * randn_safe([Nmc,1]))); % ±15% variation
% t_event: log-uniform around t_event0, spread ~ ±0.7 decades
t_event_mc   = max(1e-4, t_event0 .* 10.^(0.7*(2*rand_safe([Nmc,1])-1)));

delta_v_mc = zeros(Nmc,1);
I_mc = zeros(Nmc,1);
v_e_mc = zeros(Nmc,1);
for n=1:Nmc
    out = compute_outputs(m_sat,m_batt_mc(n),E_density,f_release_mc(n),f_gas_mc(n),eta_mc(n),dir_mc(n),t_event_mc(n));
    delta_v_mc(n) = out.delta_v;
    I_mc(n) = out.I;
    v_e_mc(n) = out.v_e;
end

% Histogram + empirical CDF of delta-v (CDF computed toolbox-free)
figure('Name','Monte Carlo \Deltav distribution','NumberTitle','off','Position',[160 160 900 450]);
subplot(1,2,1);
histogram(delta_v_mc,100,'Normalization','pdf');
xlabel('\Delta v (m/s)'); ylabel('PDF'); title('Monte Carlo PDF of \Deltav'); grid on;

subplot(1,2,2);
[x_sorted, sort_idx] = sort(delta_v_mc);
cdf_vals = (1:Nmc)'/Nmc;
plot(x_sorted, cdf_vals, 'LineWidth',1.5);
xlabel('\Delta v (m/s)'); ylabel('Cumulative probability'); title('CDF of \Deltav'); grid on;

% Summary statistics (toolbox-free percentile)
median_dv = percentile(delta_v_mc,50);
mean_dv = mean(delta_v_mc);
p95 = percentile(delta_v_mc,95);
fprintf('Monte Carlo summary: median dV = %.6f m/s, mean dV = %.6f m/s, 95th pct = %.6f m/s\n',...
    median_dv, mean_dv, p95);

%% -------------------------
% 5) Simple sensitivity ranking (Spearman rank correlation, toolbox-free)
% We'll compute ranks with average ranks for ties and then Pearson corr on ranks
params_mat = [f_release_mc, f_gas_mc, eta_mc, dir_mc, m_batt_mc];
param_names = {'f\_release','f\_gas','eta','dir\_frac','m\_batt'};
rho = zeros(size(params_mat,2),1);
for j=1:size(params_mat,2)
    ranks_param = rankdata(params_mat(:,j));
    ranks_dv = rankdata(delta_v_mc);
    R = corrcoef(ranks_param, ranks_dv);
    rho(j) = R(1,2);
end

[~,ord] = sort(abs(rho),'descend');
figure('Name','Sensitivity (Spearman)','NumberTitle','off','Position',[200 200 600 350]);
barh(abs(rho(ord)));
set(gca,'YTickLabel',param_names(ord));
xlabel('|Spearman rho|'); title('Sensitivity of \Deltav to uncertain inputs'); grid on;

%% -------------------------
% Optional: time-resolved thrust pulse examples (Gaussian) for nominal impulse
% Produce a time-resolved thrust trace for a few t_event values
t_examples = [1e-3, 1e-2, 1e-1, 1]; % seconds
I_nom = out_nom.I;
% log-spaced time grid so that even the 1 ms pulse is well resolved
t_res = logspace(-5, log10(max(t_examples)*3), 5000);
peak_max = 0;
figure('Name','Time-resolved thrust profiles (equal impulse)','NumberTitle','off','Position',[240 240 900 450]);
hold on;
for k=1:length(t_examples)
    tau = t_examples(k);
    % choose a normalized Gaussian pulse with width proportional to tau
    sigma = tau/3; mu = tau;
    thrust_gauss = (I_nom) * (1/(sigma*sqrt(2*pi))) .* exp(-0.5*((t_res-mu)/sigma).^2);
    % normalize so area equals I_nom (numerical integration)
    thrust_gauss = thrust_gauss * (I_nom / trapz(t_res, thrust_gauss));
    plot(t_res, thrust_gauss, 'LineWidth',1.2);
    peak_max = max(peak_max, max(thrust_gauss));
end
% log-log axes: equal-impulse pulses differ by ~1000x in peak thrust
set(gca, 'XScale', 'log', 'YScale', 'log');
ylim([peak_max*1e-4, peak_max*2]); xlim([t_res(1), t_res(end)]);
xlabel('Time (s)'); ylabel('Thrust (N)'); title('Example time-resolved thrust pulses (Gaussian, equal impulse)'); legend('1 ms','10 ms','100 ms','1 s');
grid on; hold off;

%% -------------------------
% Local functions (toolbox-free helpers)

function out = compute_blackbox(m_sat,m_batt,E_density,f_release,f_gas,eta,dir_frac,t_event)
    % compute E_avail and outputs
    E_avail   = m_batt .* E_density;
    E_release = f_release .* E_avail;
    m_expelled= f_gas .* m_batt;
    E_kin     = eta .* E_release;           % kinetic energy of the expelled gas
    if m_expelled > 0 && E_kin > 0
        v_gas = sqrt(2 .* E_kin ./ m_expelled);   % gas speed
        v_e = dir_frac .* v_gas;                  % effective exhaust velocity along the thrust axis
        I   = m_expelled .* v_e;                  % net impulse (dir_frac acts on the momentum)
        delta_v = I ./ m_sat;
    else
        v_e = 0; I = 0; delta_v = 0;
    end
    if t_event > 0
        F_avg = I ./ t_event;
    else
        F_avg = Inf;
    end

    out = struct('E_avail',E_avail,'E_release',E_release,'m_expelled',m_expelled,...
                 'E_kin',E_kin,'v_e',v_e,'I',I,'F_avg',F_avg,'delta_v',delta_v);
end

function pval = percentile(x,p)
    % toolbox-free percentile (linear interpolation)
    x = x(~isnan(x));
    n = numel(x);
    if n==0
        pval = NaN; return;
    end
    xs = sort(x);
    if p<=0
        pval = xs(1); return;
    elseif p>=100
        pval = xs(end); return;
    end
    % position using (1-based) method equivalent to interp
    pos = 1 + (p/100)*(n-1);
    lo = floor(pos); hi = ceil(pos);
    if lo==hi
        pval = xs(lo);
    else
        frac = pos - lo;
        pval = xs(lo) + frac*(xs(hi)-xs(lo));
    end
end

function ranks = rankdata(x)
    % returns ranks with average rank for ties (toolbox-free)
    n = numel(x);
    [xs, idx] = sort(x);
    ranks_temp = zeros(n,1);
    i = 1;
    while i <= n
        % find run of equal values
        j = i;
        while j < n && xs(j+1) == xs(i)
            j = j + 1;
        end
        % average rank for positions i..j
        avg_rank = mean(i:j);
        ranks_temp(i:j) = avg_rank;
        i = j + 1;
    end
    % map back to original order
    ranks = zeros(n,1);
    ranks(idx) = ranks_temp;
end
