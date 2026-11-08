% liion_thermal_degradation_model.m
% Arrhenius reaction rates of three example electrolytes, and Li-ion capacity fade vs
% cycle count for duty cycles of 20, 50 and 80 %.
% From the authors' Word document "Lithium Ion Battery Thermal and Degradation Model.docx".
% degradation_constant is the fade per cycle at T_ref (revised October 2026).
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 2 figures.

% Lithium-Ion Battery Thermal and Degradation Model
% ------------------------------------------------
% (1) Uses the Arrhenius equation to model reaction rates for
%     different electrolytic materials
% (2) Simulates capacity degradation as a function of duty cycle

clear; clc; close all;

%% Parameters
% Universal gas constant
R_gas = 8.314; % J/mol-K

% Define materials with Arrhenius parameters (example values)
materials = {...
    struct('name','Electrolyte_A','Ea',55000,'A_factor',1e7), ...
    struct('name','Electrolyte_B','Ea',65000,'A_factor',2e8), ...
    struct('name','Electrolyte_C','Ea',75000,'A_factor',5e9) ...
};

% Temperature range (in Kelvin)
T_range = linspace(250, 400, 100); % 250 K to 400 K

%% Arrhenius Equation Demonstration
figure;
hold on;
for i = 1:length(materials)
    mat = materials{i};
    k_rate = mat.A_factor .* exp(-mat.Ea ./ (R_gas .* T_range));
    plot(T_range, k_rate, 'LineWidth', 2, 'DisplayName', mat.name);
end
xlabel('Temperature (K)');
ylabel('Reaction Rate (1/s)');
title('Arrhenius Reaction Rates for Different Electrolytes');
legend('show');
grid on;

%% Battery Capacity Degradation Model
% Duty cycles as percentages of discharge/charge usage
duty_cycles = [0.2, 0.5, 0.8]; % 20%, 50%, 80%
N_cycles = 1000; % total simulated cycles

% Capacity fade parameters
degradation_constant = 5e-4; % fade constant per cycle at T_ref (and 100% duty)
activation_energy = 60000; % J/mol
T_ref = 298; % [K] reference temperature of degradation_constant

% Assume storage temperature = 298 K (room temp)
T_storage = 298; 

figure;
hold on;
for d = 1:length(duty_cycles)
    cycle_count = 1:N_cycles;
    duty = duty_cycles(d);

    % Arrhenius factor relative to T_ref (= 1 at T_storage = T_ref)
    k_deg = exp(-activation_energy / R_gas * (1/T_storage - 1/T_ref));

    % Capacity model: exponential decay with duty cycle scaling
    capacity_fraction = exp(-degradation_constant .* duty .* cycle_count .* k_deg);

    plot(cycle_count, capacity_fraction, 'LineWidth', 2, ...
        'DisplayName', sprintf('Duty Cycle = %.0f%%', duty*100));
end
xlabel('Cycle Count');
ylabel('Remaining Capacity Fraction');
title('Li-Ion Battery Capacity Fade vs Duty Cycle');
legend('show');
grid on;
