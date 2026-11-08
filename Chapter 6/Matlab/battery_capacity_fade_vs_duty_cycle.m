% battery_capacity_fade_vs_duty_cycle.m
% Linear Li-ion capacity fade over 1000 cycles for duty cycles of 20, 50 and 80 %.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure.
clear; clc; close all;

% Cycle range
cycles = 0:1000;

% Duty cycles to test
duty_cycles = [0.2, 0.5, 0.8];

% Capacity fade per cycle coefficient (adjustable; an illustrative order of magnitude)
base_fade_rate = 2e-4;   % capacity lost per cycle at 100% duty cycle

figure;
hold on;

for dc = duty_cycles
    fade_rate = base_fade_rate * dc;  
    capacity = 1 - fade_rate .* cycles; 
    capacity(capacity < 0) = 0;        
    plot(cycles, capacity, 'LineWidth', 2);
end

xlabel('Cycle Count');
ylabel('Remaining Capacity Fraction');
title('Li-Ion Battery Capacity Fade vs Duty Cycle');
legend('Duty Cycle = 20%','Duty Cycle = 50%','Duty Cycle = 80%', 'Location','southwest');

ylim([0 1]);   % full capacity range
grid on;
