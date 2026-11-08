% tcs_radiator_vs_collector_area.m
% Radiator area needed to reject the waste heat of a PV collector, vs collector area,
% for radiator temperatures of 300, 350 and 400 K.
% From the authors' Word document "TCS Matlab Model for Radiator Area vs Collector Area.docx".
% Solar constant 1368 W/m^2 and linear axes, as in the book's Section 6.3.1 table and
% Figure 3; the table values are printed.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 6.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: parameters at the top of the script.
% Outputs: 1 figure.

% Radiator trade example
S = 1368;            % W/m^2, solar constant as in the book (Section 6.3.1)
eta = 0.40;          % conversion efficiency (change as needed)
eps_rad = 0.85;      % emissivity
sigma = 5.670374419e-8;

A_collect = logspace(log10(20), log10(1300), 50); % collector areas from 20 to 1300 m^2
T_rad_list = [300, 350, 400]; % K

figure; hold on; grid on;
colors = lines(numel(T_rad_list));
for k=1:numel(T_rad_list)
    T = T_rad_list(k);
    Q_inc = S * A_collect;
    Q_waste = (1-eta) .* Q_inc;      % simple model
    A_rad = Q_waste ./ (eps_rad * sigma * T^4);
    plot(A_collect, A_rad, '-','Color',colors(k,:),'LineWidth',2);
end
xlabel('Collector area (m^2)');
ylabel('Required radiator area (m^2)');
legend('T_{rad}=300 K','T_{rad}=350 K','T_{rad}=400 K','Location','best');
title(sprintf('Radiator area vs collector area (eta=%.0f%%)', eta*100));

% The book's example table (Section 6.3.1), radiator at 300 K
fprintf('%8s %12s %12s %10s\n', 'A [m^2]', 'P_inc [W]', 'Q_total [W]', 'A_rad [m^2]');
for A = [20 1300]
    P_inc = S*A;  Q_total = (1-eta)*P_inc;
    fprintf('%8.0f %12.0f %12.0f %10.2f\n', A, P_inc, Q_total, Q_total/(eps_rad*sigma*300^4));
end
