function T = validate_eqflux()
%VALIDATE_EQFLUX Compare ddd-scream with SPENVIS EQFLUX (JPL equivalent-fluence method).
%   T = validate_eqflux() runs ddd-scream on the trapped-proton and trapped-electron spectra
%   of the authors' SPENVIS EQFLUX run (10,000 km, CMG coverglass 0 to 60 mil; eqflux_*.csv)
%   and compares the doses with EQFLUX's equivalent fluences converted to DDD: the 10-MeV
%   proton fluence times NIEL(10 MeV) and the 1-MeV electron fluence times NIEL(1 MeV).
%   EQFLUX gives 1-MeV-electron fluences for Pmax (Spectrolab XTJ Prime); its trapped-proton
%   values are converted to 10-MeV protons with its damage ratio for Pmax, 1110.
%   The two methods use different damage data, so the levels differ; the dependence on the
%   coverglass thickness should agree.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
P = readmatrix(fullfile(here, 'eqflux_protons.csv'), 'NumHeaderLines', 3);
Q = readmatrix(fullfile(here, 'eqflux_electrons.csv'), 'NumHeaderLines', 3);
Ep = [P(:, 1); P(end, 2)]; Pp = [P(:, 3); P(end, 3) - P(end, 4)];
k = Q(:, 3) > 0; Ee = Q(k, 1); Pe = Q(k, 3);
mil = [0 1 2 3 6 12 20 30 60];
% EQFLUX summary table, trapped protons (Pmax) and trapped electrons, 1-MeV-electron fluence [cm^-2]
p1e = [5.430e20 1.333e19 2.646e18 1.027e18 1.366e17 1.629e16 2.500e15 9.326e14 1.945e14];
e1e = [1.313e15 1.014e15 8.213e14 7.258e14 5.936e14 3.796e14 2.363e14 1.454e14 5.307e13];
c = ddd_cell('Emcore ATJ');
nl = split(c.niel, '|');
Dp = zeros(size(mil)); De = Dp;
for i = 1:numel(mil)
    L = {'CMG', mil(i)*25.4};
    [Eo, f] = ddd_slowed_spectrum(Ep, Pp, L, 'proton');
    Dp(i) = ddd_dose(Eo, f, 'proton', 1, nl(1));
    [Eo, f] = ddd_slowed_spectrum(Ee, Pe, L, 'electron');
    De(i) = ddd_dose(Eo, f, 'electron', c.n, nl(end));
end
DpEQ = p1e/1110 * ddd_niel(10, 'proton', nl(1));
DeEQ = e1e * ddd_niel(1, 'electron', nl(end));
T = table(mil', Dp', DpEQ', (Dp./DpEQ)', De', DeEQ', (De./DeEQ)', 'VariableNames', ...
    {'mil', 'Dp', 'Dp_EQFLUX', 'ratio_p', 'De', 'De_EQFLUX', 'ratio_e'});
if nargout == 0
    fprintf('%5s %10s %10s %6s | %10s %10s %6s\n', 'mil', 'Dp', 'EQFLUX', 'ratio', 'De', 'EQFLUX', 'ratio');
    fprintf('%5g %10.3e %10.3e %6.2f | %10.3e %10.3e %6.2f\n', table2array(T)');
    clear T
end
end
