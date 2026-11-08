function [Eout, f, info] = ddd_slowed_spectrum(E, Phi, layers, particle, opts)
%DDD_SLOWED_SPECTRUM Differential spectrum behind slab shielding for an omnidirectional fluence.
%   [Eout, f] = ddd_slowed_spectrum(E, Phi, layers, particle) transports an omnidirectional
%   integral fluence spectrum Phi(>E) [cm^-2] (energies E [MeV]) through a stack of slab
%   shields and returns the differential fluence f [cm^-2 MeV^-1] at the energies Eout [MeV]
%   that reaches the cell from that side.
%   layers: cell array {material, thickness_um; ...}, outermost layer first (materials in
%   data/materials.csv); [] or {} for no shielding. particle: 'proton' or 'electron'.
%
%   Method (continuous slowing down, straight-line paths, as in the NRL DDD method):
%   a particle that leaves the stack with energy E' at angle theta (mu = cos theta) entered
%   each layer with the energy E0 for which R(E0) = R(E') + t/mu, so
%       f(E') = h * integral_0^1 g(E0) * dE0/dE' dmu,   dE0/dE' = prod S(E0)/S(E'),
%   with g = -dPhi/dE the incident differential fluence and h the share of the
%   omnidirectional fluence that arrives through this side (1/2: one hemisphere; the
%   fluence counted is the track-length fluence, which gives the dose in a thin layer).
%
%   Options (name-value):
%     SpectrumType  'integral' (default): Phi is the integral fluence above E (cm^-2);
%                   'differential': Phi is the differential fluence (cm^-2 MeV^-1)
%     Tail          'none' (default): no particles above the last energy;
%                   'powerlaw': the last segment of the spectrum is extended as a power law
%                   up to the end of the stopping-power table
%     Range         'csda' (default): path length (CSDA range) along the straight path;
%                   'projected': protons use the projected range instead (NIST PSTAR's,
%                   which includes the detour of multiple scattering), with the stopping
%                   power taken from its derivative, as with SRIM range tables
%     Hemisphere    h (default 0.5)
%     Npoints       number of output energies (default 200, logarithmic)
%     Nmu           number of Gauss-Legendre angles (default 400)
%     Emin          lowest output energy [MeV] (default 1e-3 for protons, 1e-2 for electrons)
%
%   [Eout, f, info] = ddd_slowed_spectrum(...) also returns info.tail, the incident fluence
%   above the energies counted (cm^-2; integral spectra only, else NaN), info.total, the
%   incident fluence counted, and info.methods, how each layer's table was obtained.

arguments
    E (:,1) double {mustBePositive, mustBeFinite}
    Phi (:,1) double {mustBeNonnegative, mustBeFinite}
    layers
    particle (1,:) char {mustBeMember(particle, {'proton', 'electron'})}
    opts.SpectrumType (1,:) char {mustBeMember(opts.SpectrumType, {'integral', 'differential'})} = 'integral'
    opts.Tail (1,:) char {mustBeMember(opts.Tail, {'none', 'powerlaw'})} = 'none'
    opts.Range (1,:) char {mustBeMember(opts.Range, {'csda', 'projected'})} = 'csda'
    opts.Hemisphere (1,1) double {mustBeNonnegative} = 0.5
    opts.Npoints (1,1) double {mustBeInteger, mustBeGreaterThan(opts.Npoints, 1)} = 200
    opts.Nmu (1,1) double {mustBeInteger, mustBePositive} = 400
    opts.Emin (1,1) double = NaN
end
assert(numel(E) == numel(Phi) && numel(E) >= 2, 'ddd:spectrum', ...
    'ddd_slowed_spectrum: E and Phi must have the same length (at least 2)');
assert(all(diff(E) > 0), 'ddd:spectrum', 'ddd_slowed_spectrum: energies must increase strictly');

% shields (outermost first) as material structs and areal thicknesses [g/cm^2]
if isempty(layers), layers = cell(0, 2); end
assert(iscell(layers) && size(layers, 2) == 2, 'ddd:layers', ...
    'ddd_slowed_spectrum: layers must be a cell array {material, thickness_um; ...}');
nl = size(layers, 1);
mats = cell(nl, 1); t = zeros(1, nl); methods = strings(nl, 1);
for k = 1:nl
    assert(isnumeric(layers{k, 2}) && isscalar(layers{k, 2}) && layers{k, 2} >= 0, 'ddd:layers', ...
        'ddd_slowed_spectrum: thickness of layer %d must be a number >= 0 (um)', k);
    mats{k} = ddd_material(layers{k, 1}, particle);
    if strcmp(opts.Range, 'projected') && strcmp(particle, 'proton')
        m = mats{k};
        m.S = m.E ./ (m.Rp .* gradient(log(m.Rp), log(m.E)));
        m.R = m.Rp;
        mats{k} = m;
    end
    t(k) = layers{k, 2}*1e-4*mats{k}.density;         % um -> g/cm^2
    methods(k) = mats{k}.method;
end
if isempty(mats), tab = ddd_material('SiO2', particle); else, tab = mats{1}; end
Etab = tab.E(end);                                     % end of the stopping-power tables

% incident differential spectrum
[g, Eend, tail, total] = incident(E, Phi, opts.SpectrumType, opts.Tail, Etab);

Emin = opts.Emin;
if isnan(Emin), Emin = 1e-3; if strcmp(particle, 'electron'), Emin = 1e-2; end, end
assert(Emin < Eend, 'ddd:spectrum', 'ddd_slowed_spectrum: Emin must be below the highest energy');
Eout = logspace(log10(Emin), log10(Eend), opts.Npoints)';
[xmu, wmu] = gauss01(opts.Nmu);                        % angle nodes on (0,1), as a row

Ein = repmat(Eout, 1, numel(xmu));                     % energy leaving the innermost layer
jac = ones(size(Ein));
for k = nl:-1:1                                        % from the cell outwards
    m = mats{k};
    lE = log(m.E); lR = log(m.R); lS = log(m.S);
    Rout = exp(interp1(lE, lR, log(Ein), 'linear', 'extrap'));
    Enew = exp(interp1(lR, lE, log(Rout + t(k)./xmu), 'linear', NaN));
    Sout = exp(interp1(lE, lS, log(Ein), 'linear', 'extrap'));
    Snew = exp(interp1(lE, lS, log(Enew), 'linear', NaN));
    jac = jac .* Snew ./ Sout;
    Ein = Enew;
end
v = g(Ein) .* jac;
v(~isfinite(v)) = 0;                                   % beyond the tables or the spectrum
f = opts.Hemisphere * (v * wmu(:));
info = struct('tail', tail, 'total', total, 'Eend', Eend, 'methods', methods);
end

function [g, Eend, tail, total] = incident(E, Phi, type, tailmode, Etab)
% g(x) = incident differential fluence; Eend = highest energy with particles
if strcmp(type, 'integral')
    last = find(Phi > 0, 1, 'last');
    assert(~isempty(last), 'ddd:spectrum', 'ddd_slowed_spectrum: the spectrum is zero');
    total = Phi(1); tail = Phi(last);
    if last < numel(E)                                 % spectrum ends: linear fall to zero
        Eend = E(last + 1); tail = 0;
    else
        Eend = E(last);
    end
    gam = diff(log(Phi)) ./ diff(log(E));              % local power-law index of Phi(E)
    if strcmp(tailmode, 'powerlaw') && tail > 0
        p = find(isfinite(gam) & gam < 0, 1, 'last');
        if ~isempty(p) && Etab > Eend
            gt = gam(p);
            tail = Phi(last) * (Etab/Eend)^gt;         % still above the end of the tables
            g = @(x) intdiff(x, E, Phi, gam, Eend) + (x >= Eend & x < Etab) .* (-gt*Phi(last)./x .* (x/Eend).^gt);
            Eend = Etab;
            return
        end
    end
    g = @(x) intdiff(x, E, Phi, gam, Eend);
else
    tail = NaN;
    if strcmp(tailmode, 'powerlaw')
        s = diff(log(Phi)) ./ diff(log(E));
        p = numel(E) - 1;
        assert(Phi(end) > 0 && Phi(end-1) > 0 && s(p) < -1, 'ddd:spectrum', ...
            'ddd_slowed_spectrum: no power-law tail possible (last segment must fall faster than E^-1)');
        ge = Phi(end); Ee = E(end);
        g = @(x) difspec(x, E, Phi) + (x >= Ee & x < Etab) .* ge .* (x/Ee).^s(p);
        Eend = Etab;
    else
        g = @(x) difspec(x, E, Phi);
        Eend = E(end);
    end
    total = trapz(log(E), Phi.*E);
end
end

function d = intdiff(x, E, Phi, gam, Eend)
% -dPhi/dE of the integral spectrum: power law between positive points, linear to a final zero
d = zeros(size(x));
in = x >= E(1) & x < Eend;
j = discretize(x(in), [E; Inf]);
xj = x(in);
pl = Phi(j) > 0 & Phi(min(j+1, numel(E))) > 0;
dj = zeros(size(xj));
dj(pl) = -gam(j(pl)) .* Phi(j(pl)) .* (xj(pl) ./ E(j(pl))).^gam(j(pl)) ./ xj(pl);
lin = ~pl & Phi(j) > 0;
dj(lin) = Phi(j(lin)) ./ (E(j(lin)+1) - E(j(lin)));
d(in) = max(dj, 0);
end

function d = difspec(x, E, Phi)
% differential spectrum: log-log interpolation between positive points, linear otherwise
d = zeros(size(x));
in = x >= E(1) & x <= E(end);
xj = x(in);
j = min(discretize(xj, E), numel(E) - 1);
a = Phi(j); b = Phi(j + 1);
u = (log(xj) - log(E(j))) ./ (log(E(j+1)) - log(E(j)));
dj = a + (b - a).*u;
pos = a > 0 & b > 0;
dj(pos) = exp(log(a(pos)) + (log(b(pos)) - log(a(pos))).*u(pos));
d(in) = dj;
end

function [x, w] = gauss01(n)
% Gauss-Legendre nodes and weights on (0, 1) (Golub-Welsch), as rows; weights sum to 1
persistent nlast xl wl
if isequal(n, nlast), x = xl; w = wl; return, end
b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
[V, D] = eig(diag(b, 1) + diag(b, -1));
[x, o] = sort((diag(D)' + 1)/2);
w = V(1, o).^2;
nlast = n; xl = x; wl = w;
end
