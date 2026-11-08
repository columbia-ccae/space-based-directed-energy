% earth_space_losses_single_point.m
% A worst case for space-to-Earth beaming: all Earth-space loss components (ITU-R
% P.618), the cross-polarisation discrimination and the sky noise temperature at
% 55 GHz, 5 deg elevation, for the loss exceeded 0.001 % of an average year at the
% South Sudan receiver site; for comparison, the total at the power-beaming
% frequencies for the same case.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox. Tested
%   with R2026b.
% Inputs: ITU-R digital maps (downloaded once by get_itu_maps.m); parameters below.
% Outputs: console output.

get_itu_maps();   % downloads (once) and adds the ITU-R P.618 digital maps to the path
site = {'South Sudan', 6.8770, 31.3070};   % name, latitude [deg N], longitude [deg E]
f_GHz = 55;                   % frequency [GHz]
el = 5;                       % elevation angle [deg]
p = 0.001;                    % annual exceedance [%]
eta = 0.90;                   % receive antenna efficiency (enters the scintillation)
f_beam = [2.45 5.8 10];       % power-beaming frequencies for comparison [GHz]

[L, xpd, Tsky] = p618_losses(site{2}, site{3}, f_GHz*1e9, el, p, AntennaEfficiency=eta);

fprintf('%s (%.2f N, %.2f E), %g GHz, %g deg elevation\n', site{:}, f_GHz, el);
fprintf('Losses exceeded %g %% of an average year (ITU-R P.618):\n', p);
names = {'gases', 'clouds', 'rain', 'scintillation'};
fields = {'Ag', 'Ac', 'Ar', 'As'};
for k = 1:4
    fprintf('  %-14s %7.1f dB  (taken at %g %%)\n', names{k}, L.(fields{k}), L.Exceedance(k));
end
fprintf('  %-14s %7.1f dB  = Ag + sqrt((Ar + Ac)^2 + As^2)\n', 'total', L.At);
fprintf('Cross-polarisation discrimination %.1f dB; sky noise temperature %.0f K\n', xpd, Tsky);

Lb = p618_losses(site{2}, site{3}, f_beam*1e9, el, p, AntennaEfficiency=eta);
fprintf('Same case at the power-beaming frequencies: total %s dB at %s GHz\n', ...
    strjoin(compose('%.1f', Lb.At(:)'), ' / '), strjoin(compose('%g', f_beam), ' / '));
