function N = ddd_niel(E, particle, material)
%DDD_NIEL Nonionizing energy loss (NIEL) of protons or electrons.
%   N = ddd_niel(E, particle) returns the NIEL [MeV cm^2/g] in GaAs at the energies E [MeV]
%   for particle 'proton' or 'electron', interpolated log-log in the tables
%   data/niel_<particle>s_<material>.csv: zero below the lowest energy with a nonzero value,
%   constant above the last tabulated energy.
%   N = ddd_niel(E, particle, material) uses the table of another material (e.g. 'GaAs').
%   T = ddd_niel([], particle, material) returns the table itself (fields E, N, source).

persistent cache
if isempty(cache), cache = containers.Map(); end
if nargin < 3 || isempty(material), material = 'GaAs'; end
particle = lower(char(particle));
assert(any(strcmp(particle, {'proton', 'electron'})), 'ddd:particle', ...
    'ddd_niel: particle must be ''proton'' or ''electron''');
key = [particle '|' char(material)];
if ~isKey(cache, key)
    here = fileparts(mfilename('fullpath'));
    file = fullfile(here, 'data', sprintf('niel_%ss_%s.csv', particle, material));
    if ~isfile(file)
        d = dir(fullfile(here, 'data', sprintf('niel_%ss_*.csv', particle)));
        error('ddd:niel', 'ddd_niel: no NIEL table for %s in %s; available: %s', particle, char(material), ...
            strjoin(erase({d.name}, {sprintf('niel_%ss_', particle), '.csv'}), ', '));
    end
    M = readtable(file, 'CommentStyle', '#');
    src = regexp(fileread(file), '^# Source: ([^\n]*)', 'tokens', 'once', 'lineanchors');
    cache(key) = struct('E', M{:, 1}, 'N', M{:, 2}, 'source', string(src));
end
T = cache(key);
if isempty(E)
    N = T;
    return
end
pos = T.N > 0;
Ep = T.E(pos); Np = T.N(pos);
N = zeros(size(E));
in = E >= Ep(1);
N(in) = exp(interp1(log(Ep), log(Np), log(min(E(in), Ep(end))), 'linear'));
% displacement threshold: linear rise from the last zero entry to the first nonzero one
z = find(T.E < Ep(1) & T.N <= 0, 1, 'last');
if ~isempty(z)
    r = E >= T.E(z) & E < Ep(1);
    N(r) = Np(1) * (E(r) - T.E(z)) / (Ep(1) - T.E(z));
end
end
