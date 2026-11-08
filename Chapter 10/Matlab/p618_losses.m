function [L, xpd, Tsky] = p618_losses(lat, lon, f, el, p, opts)
%P618_LOSSES Earth-space propagation losses (ITU-R P.618) at one receiver site.
%   L = p618_losses(lat, lon, f, el, p) returns the losses [dB] exceeded p % of an
%   average year at latitude lat and longitude lon [deg], for the frequencies f [Hz]
%   and the elevation angles el [deg] (both may be vectors). L has the fields
%     Ag, Ac, Ar, As   gaseous, cloud, rain and scintillation attenuation
%     At               total attenuation
%   each of size numel(f) x numel(el), and Exceedance, the percentages at which
%   Ag, Ac, Ar, As and At were evaluated.
%   [L, xpd, Tsky] = p618_losses(...) also returns the cross-polarisation
%   discrimination [dB] and the sky noise temperature [K].
%   p618_losses(..., AntennaDiameter=D, AntennaEfficiency=eta) sets the receive
%   antenna, which enters the scintillation (p618Config defaults otherwise).
%
%   The components are evaluated at the percentages at which ITU-R P.618 combines
%   them into the total, At = Ag + sqrt((Ar + Ac)^2 + As^2): rain at p (at most 5 %,
%   the end of the rain model), scintillation at p (at least 0.01 %, the lowest
%   supported value), gases and clouds at p but at least 5 % (P.618-14 maps, MATLAB
%   R2026a and later; 1 % with the P.618-13 maps of earlier releases).
%   The site parameters (station height, temperature, pressure, water vapour, rain
%   rate, cloud content) come from the ITU-R digital maps: call get_itu_maps first.
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later with the Satellite Communications Toolbox. Tested
%   with R2026b.
% Inputs: see above; f within 1-55 GHz, el within 5-90 deg, p within 0.001-50 %.
% Outputs: see above.

arguments
    lat (1,1) double
    lon (1,1) double
    f double
    el double
    p (1,1) double
    opts.AntennaDiameter (1,1) double = NaN
    opts.AntennaEfficiency (1,1) double = NaN
end

assert(p >= 0.001 && p <= 50, 'p618_losses: p must lie between 0.001 and 50 percent.');
if isMATLABReleaseOlderThan('R2026a')
    pGasCloud = 1;    % P.618-13
else
    pGasCloud = 5;    % P.618-14
end
cfg = p618Config;
cfg.Latitude = lat;
cfg.Longitude = lon;
cfg.GasAnnualExceedance = max(p, pGasCloud);
cfg.CloudAnnualExceedance = max(p, pGasCloud);
cfg.RainAnnualExceedance = min(p, 5);
cfg.ScintillationAnnualExceedance = max(p, 0.01);
cfg.TotalAnnualExceedance = p;
if ~isnan(opts.AntennaDiameter),   cfg.AntennaDiameter = opts.AntennaDiameter;     end
if ~isnan(opts.AntennaEfficiency), cfg.AntennaEfficiency = opts.AntennaEfficiency; end

sz = [numel(f) numel(el)];
L = struct('Ag', zeros(sz), 'Ac', zeros(sz), 'Ar', zeros(sz), 'As', zeros(sz), 'At', zeros(sz));
xpd = zeros(sz);
Tsky = zeros(sz);
for i = 1:numel(f)
    cfg.Frequency = f(i);
    for j = 1:numel(el)
        cfg.ElevationAngle = el(j);
        if nargout > 1
            [pl, xpd(i,j), Tsky(i,j)] = p618PropagationLosses(cfg);
        else
            pl = p618PropagationLosses(cfg);
        end
        L.Ag(i,j) = pl.Ag;
        L.Ac(i,j) = pl.Ac;
        L.Ar(i,j) = pl.Ar;
        L.As(i,j) = pl.As;
        L.At(i,j) = pl.At;
    end
end
L.Exceedance = [cfg.GasAnnualExceedance cfg.CloudAnnualExceedance ...
    cfg.RainAnnualExceedance cfg.ScintillationAnnualExceedance p];
end
