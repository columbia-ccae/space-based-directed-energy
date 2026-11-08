function m = ddd_material(name, particle)
%DDD_MATERIAL Stopping power and range of a shield material.
%   m = ddd_material(name, particle) returns the material NAME of data/materials.csv for
%   particle 'proton' or 'electron' as a struct with fields
%     name     material name
%     density  [g/cm^3]
%     E        kinetic energy [MeV]
%     S        total mass stopping power [MeV cm^2/g]
%     R        CSDA range [g/cm^2]
%     Rp       projected range [g/cm^2] (protons; equal to R for electrons)
%     method   how the table was obtained (text)
%   Electrons: the material's NIST ESTAR table. Protons: its NIST PSTAR table, a Bragg-additivity
%   mixture of PSTAR tables, or the PSTAR table of a similar material scaled by the ratio of the
%   Bethe stopping powers of the two compositions (see data/materials.csv and the README).
%
%   T = ddd_material() returns the list of materials (a table).

persistent cache list idx
here = fileparts(mfilename('fullpath'));
if isempty(list)
    list = readtable(fullfile(here, 'data', 'materials.csv'), 'CommentStyle', '#', 'TextType', 'string', ...
        'Delimiter', ',');
    idx = readtable(fullfile(here, 'data', 'nist', 'index.csv'), 'CommentStyle', '#', 'TextType', 'string', ...
        'Delimiter', ',');
    cache = containers.Map();
end
if nargin == 0
    m = list;
    return
end
particle = lower(char(particle));
assert(any(strcmp(particle, {'proton', 'electron'})), 'ddd:particle', ...
    'ddd_material: particle must be ''proton'' or ''electron''');
i = find(strcmpi(list.material, name), 1);
if isempty(i)
    error('ddd:material', 'ddd_material: unknown material "%s"; known: %s', name, strjoin(list.material, ', '));
end
key = lower(list.material(i)) + "|" + particle;
if isKey(cache, key)
    m = cache(key);
    return
end

if strcmp(particle, 'electron')
    t = nist(here, 'estar', list.electrons(i));
    method = "NIST ESTAR " + list.electrons(i);
else
    spec = split(list.protons(i), ':');
    switch spec(1)
        case "pstar"
            t = nist(here, 'pstar', spec(2));
            method = "NIST PSTAR " + spec(2);
        case "bragg"
            parts = split(spec(2), ';');
            t = []; S = 0; wsum = 0; Rinv = 0; detour = 0;
            for k = 1:numel(parts)
                kw = split(parts(k), '=');
                w = str2double(kw(2));
                tk = nist(here, 'pstar', kw(1));
                if isempty(t), t = tk; end
                assert(isequal(tk.E, t.E), 'ddd:grid', 'ddd_material: PSTAR grids differ (%s)', kw(1));
                S = S + w*tk.S; wsum = wsum + w; Rinv = Rinv + w./tk.R(1);
                detour = detour + w*tk.Rp./tk.R;
            end
            assert(abs(wsum - 1) < 1e-3, 'ddd:weights', 'ddd_material: Bragg weights of %s do not sum to 1', name);
            t.S = S;
            t.R = csda_range(t.E, S, 1/Rinv);
            t.Rp = t.R .* detour;                       % mass-weighted detour factor
            method = "Bragg additivity of NIST PSTAR " + spec(2);
        case "scaled"
            t = nist(here, 'pstar', spec(2));
            ref = idx(strcmp(idx.key, spec(2)), :);
            tgt = idx(strcmp(idx.key, list.electrons(i)), :);
            F = ddd_bethe_ratio(t.E, tgt.ZA, tgt.I_eV, ref.ZA, ref.I_eV);
            t.S = t.S .* F;
            detour = t.Rp ./ t.R;                       % the reference's detour factor
            t.R = csda_range(t.E, t.S, t.R(1)/F(1));
            t.Rp = t.R .* detour;
            method = sprintf('NIST PSTAR %s scaled to Z/A %.4f, I %g eV (Bethe ratio, constant below 1 MeV)', ...
                spec(2), tgt.ZA, tgt.I_eV);
        otherwise
            error('ddd:spec', 'ddd_material: unknown proton table "%s" for %s', list.protons(i), name);
    end
end
m = struct('name', list.material(i), 'density', list.density_g_per_cm3(i), ...
    'E', t.E, 'S', t.S, 'R', t.R, 'Rp', t.Rp, 'method', string(method));
cache(key) = m;
end

function t = nist(here, prog, key)
M = readmatrix(fullfile(here, 'data', 'nist', sprintf('%s_%s.csv', prog, key)), 'NumHeaderLines', 3);
t = struct('E', M(:, 1), 'S', M(:, 4), 'R', M(:, 5), 'Rp', M(:, 5));
if size(M, 2) >= 6, t.Rp = M(:, 6); end            % PSTAR projected range
end

function R = csda_range(E, S, R1)
% R(E) = R(E1) + integral of dE/S, trapezoidal rule in ln E
y = E ./ S;
R = R1 + [0; cumsum(diff(log(E)) .* (y(1:end-1) + y(2:end)) / 2)];
end
