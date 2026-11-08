function F = ddd_bethe_ratio(E, ZA, I, ZAref, Iref, Ec)
%DDD_BETHE_RATIO Ratio of proton mass stopping powers of two materials from the Bethe formula.
%   F = ddd_bethe_ratio(E, ZA, I, ZAref, Iref) returns S/Sref at the proton energies E [MeV]
%   for a material with mean Z/A ratio ZA [mol/g] and mean excitation energy I [eV] relative
%   to a reference material (ZAref, Iref):
%       S ~ (Z/A) / beta^2 * (ln(2 m c^2 beta^2 gamma^2 / I) - beta^2).
%   Below Ec (default 1 MeV), where the Bethe formula fails, the ratio is held at its value at Ec.

if nargin < 6, Ec = 1; end
x = max(E, Ec);
F = bethe(x, ZA, I) ./ bethe(x, ZAref, Iref);
end

function B = bethe(E, ZA, I)
mp = 938.27209;                  % proton rest energy [MeV]
mec2 = 0.51099895e6;             % electron rest energy [eV]
g = 1 + E/mp;
b2 = 1 - 1./g.^2;
B = ZA ./ b2 .* (log(2*mec2*b2.*g.^2 ./ I) - b2);
end
