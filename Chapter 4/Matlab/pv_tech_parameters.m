function [tech, spec] = pv_tech_parameters()
%PV_TECH_PARAMETERS Cell parameters and spectral grid shared by the two SBSP PV scripts.
%   [tech, spec] = pv_tech_parameters() returns
%     tech - cell array, one row per technology:
%            {name, Eg [eV], IQE, ERE, FF, AR_eff}
%     spec - wavelength grid of the AM0 spectrum: lambda_min, lambda_max [m], N
%   Used by SBSP_PV_Comparison_Efficiency_Bandgap_IncidenceAngle.m and
%   SBSP_PV_Model_GaAs_Si_Perovskite.m, so that both scripts use the same inputs.
%
%   The values are ILLUSTRATIVE: typical of good single-junction cells and
%   within published ranges, but not the data of a specific cell. Edit them here.
%     Eg     - bandgap
%     IQE    - internal quantum efficiency above the bandgap (taken as flat)
%     ERE    - external radiative efficiency; the dark saturation current is
%              J0 = J0_rad/ERE, so ERE sets the open-circuit-voltage loss
%              (each factor of 10 costs about 60 mV); reported values for the best
%              perovskite cells are about 0.25-2 %
%     FF     - fill factor
%     AR_eff - fraction of the Fresnel reflection removed by the anti-reflection coating
%   These are the values of the comparison script that produced the book's
%   Figures 10-11 (Chapter 4): GaAs 27.1 %, perovskite 20.9 %, Si 20.4 % at normal
%   incidence. Si and perovskite differ by only 0.5 percentage points, about the
%   uncertainty of the parameters.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 4.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2019b or later, no toolboxes. Tested with R2026b.
% Inputs: none.
% Outputs: the cell-parameter table and the spectral grid.

tech = {
  'Si',         1.12, 0.95, 1e-3, 0.78, 0.995;
  'GaAs',       1.42, 0.98, 5e-2, 0.88, 0.998;
  'Perovskite', 1.60, 0.92, 2e-3, 0.82, 0.98;
};

spec.lambda_min = 200e-9;    % m
spec.lambda_max = 4000e-9;   % m
spec.N          = 8000;      % number of wavelength points
end
