function D = ddd_dose(E, f, particle, n, material)
%DDD_DOSE Displacement damage dose of a differential fluence spectrum.
%   D = ddd_dose(E, f, particle) returns the displacement damage dose [MeV/g] in GaAs of the
%   differential fluence f [cm^-2 MeV^-1] at the energies E [MeV] (increasing):
%       D = integral(f * NIEL dE).
%   D = ddd_dose(E, f, 'electron', n) returns the 1-MeV-equivalent electron dose
%       D = NIEL(1 MeV)^(1-n) * integral(f * NIEL^n dE).
%   D = ddd_dose(E, f, particle, n, material) uses the NIEL of another material.
%   f may have several columns (one dose per column). The integral is evaluated with the
%   trapezoidal rule in ln E on the given energies.

if nargin < 4 || isempty(n), n = 1; end
if nargin < 5, material = 'GaAs'; end
E = E(:);
if isvector(f), f = f(:); end
assert(size(f, 1) == numel(E), 'ddd:dose', 'ddd_dose: f must have one row per energy');
assert(all(diff(E) > 0), 'ddd:dose', 'ddd_dose: energies must increase strictly');
S = ddd_niel(E, particle, material);
S1 = ddd_niel(1, particle, material);
D = S1^(1-n) * trapz(log(E), f .* (S.^n .* E), 1);
end
