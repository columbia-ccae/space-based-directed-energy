function R = ddd_scream(protons, electrons, opts)
%DDD_SCREAM Solar-cell degradation with the displacement damage dose method.
%   R = ddd_scream(protons, electrons) computes the displacement damage dose (DDD) in a
%   GaAs-based cell behind 2 mil of CMG coverglass (back fully shielded) for omnidirectional
%   fluence spectra, and the remaining fraction of Pmax of an Emcore ATJ cell.
%   protons, electrons: an Excel or text file in the SCREAM input format (energy [MeV] in
%   column A, fluence in the next columns, from row 5; see ddd_read_spectrum), a matrix
%   [E Phi1 Phi2 ...], a cell array of these to add several sources (e.g. trapped and solar
%   protons), or [] to leave the particle out. Several fluence columns give one result per
%   column (e.g. a time series); all inputs must then have the same number of columns.
%
%   Options (name-value):
%     Front         front shield layers {material, thickness_um; ...}, outermost first
%                   (default {'CMG', 50.8}); materials in data/materials.csv
%     Back          back shield layers, or 'infinite' (default) if no particle reaches
%                   the cell from behind
%     Cell          cell in data/cells.csv (default 'Emcore ATJ'); '' for doses only
%     Parameter     cell parameter (default 'Pmax')
%     NIEL          NIEL table, one for both particles ('GaAs') or 'protons|electrons'
%                   ('GaAs|GaAs_Summers1993'); default: the cell's, else 'GaAs'
%     ElectronN     exponent n of the electron NIEL (default: the cell's, else 1)
%     SpectrumType  'integral' (default) or 'differential' fluence
%     Tail          'none' (default) or 'powerlaw' above the last energy (see
%                   ddd_slowed_spectrum)
%     Range         'csda' (default) or 'projected' proton ranges (see ddd_slowed_spectrum)
%     Npoints, Nmu  energies and angles of the transport (default 200, 400)
%
%   R: struct with, per spectrum (row vectors),
%     Dp, De        proton DDD and 1-MeV-equivalent electron DDD [MeV/g] (front + back)
%     DpFront, DpBack, DeFront, DeBack   the same by side
%     Dpe           proton DDD equivalent to De on the cell's curves (Eq. 7 of Messenger
%                   et al., 2010); Dd = Dp + Dpe, the total proton-equivalent DDD
%     rp, re, r     remaining fraction for protons only, electrons only and both
%   and, for all spectra together,
%     tailp, taile  largest incident fluence above the energies counted [cm^-2], over the
%                   sources and spectra, to check what the spectra leave out (NaN for
%                   differential spectra, where it is not known)
%     Ep, fp, Ee, fe  the slowed-down spectra at the cell, one column per spectrum, on the
%                   energy grid of the first source (other sources are added on that grid)
%     cell, parameter, niel, n, front, back, coefficients   the settings used.

arguments
    protons = []
    electrons = []
    opts.Front = {'CMG', 50.8}
    opts.Back = 'infinite'
    opts.Cell (1,:) char = 'Emcore ATJ'
    opts.Parameter (1,:) char = 'Pmax'
    opts.NIEL (1,:) char = ''
    opts.ElectronN double = []
    opts.SpectrumType (1,:) char {mustBeMember(opts.SpectrumType, {'integral', 'differential'})} = 'integral'
    opts.Tail (1,:) char {mustBeMember(opts.Tail, {'none', 'powerlaw'})} = 'none'
    opts.Range (1,:) char {mustBeMember(opts.Range, {'csda', 'projected'})} = 'csda'
    opts.Npoints (1,1) double = 200
    opts.Nmu (1,1) double = 400
end

coef = [];
if ~isempty(opts.Cell), coef = ddd_cell(opts.Cell, opts.Parameter); end
niel = opts.NIEL;
if isempty(niel), if isempty(coef), niel = 'GaAs'; else, niel = char(coef.niel); end, end
nielpe = strtrim(split(string(niel), '|'));          % 'protons|electrons' or one table for both
if isscalar(nielpe), nielpe = [nielpe; nielpe]; end
n = opts.ElectronN;
if isempty(n), if isempty(coef), n = 1; else, n = coef.n; end, end
infback = ischar(opts.Back) && strcmpi(opts.Back, 'infinite');
topt = {'SpectrumType', opts.SpectrumType, 'Tail', opts.Tail, 'Range', opts.Range, ...
    'Npoints', opts.Npoints, 'Nmu', opts.Nmu};

[pF, pB, Ep, fp, tailp] = dose(protons, 'proton', 1, nielpe(1), opts.Front, opts.Back, infback, topt);
[eF, eB, Ee, fe, taile] = dose(electrons, 'electron', n, nielpe(2), opts.Front, opts.Back, infback, topt);
ns = max([numel(pF), numel(eF), 1]);
[pF, pB, eF, eB] = deal(fill(pF, ns), fill(pB, ns), fill(eF, ns), fill(eB, ns));

R = struct('Dp', pF + pB, 'De', eF + eB, 'DpFront', pF, 'DpBack', pB, 'DeFront', eF, 'DeBack', eB, ...
    'Dpe', NaN(1, ns), 'Dd', NaN(1, ns), 'rp', NaN(1, ns), 're', NaN(1, ns), 'r', NaN(1, ns), ...
    'tailp', tailp, 'taile', taile, 'Ep', Ep, 'fp', fp, 'Ee', Ee, 'fe', fe, ...
    'cell', string(opts.Cell), 'parameter', string(opts.Parameter), 'niel', string(niel), 'n', n, ...
    'front', {opts.Front}, 'back', {opts.Back}, 'coefficients', coef);
if ~isempty(coef)
    [R.r, R.Dd] = ddd_degradation(R.Dp, R.De, opts.Cell, opts.Parameter);
    R.Dpe = R.Dd - R.Dp;
    R.rp = ddd_degradation(R.Dp, 0*R.De, opts.Cell, opts.Parameter);
    R.re = ddd_degradation(0*R.Dp, R.De, opts.Cell, opts.Parameter);
end
end

function x = fill(x, ns)
if isempty(x), x = zeros(1, ns); end
assert(numel(x) == ns, 'ddd:spectra', 'ddd_scream: the inputs have different numbers of spectra');
end

function [DF, DB, Eo, F, tail] = dose(src, particle, n, niel, front, back, infback, topt)
DF = []; DB = []; Eo = []; F = []; tail = 0;
if isempty(src), return, end
if ~iscell(src), src = {src}; end
spec = cell(numel(src), 2);                            % {E, Phi} of each source
for s = 1:numel(src)
    if ischar(src{s}) || isstring(src{s})
        [spec{s, 1}, spec{s, 2}] = ddd_read_spectrum(src{s});
    else
        assert(isnumeric(src{s}) && size(src{s}, 2) >= 2, 'ddd:spectra', ...
            'ddd_scream: a spectrum must be a file name or a matrix [E Phi1 Phi2 ...]');
        spec{s, 1} = src{s}(:, 1); spec{s, 2} = src{s}(:, 2:end);
    end
end
ns = size(spec{1, 2}, 2);
assert(all(cellfun(@(x) size(x, 2), spec(:, 2)) == ns), 'ddd:spectra', ...
    'ddd_scream: the sources have different numbers of spectra');
np = topt{find(strcmp(topt, 'Npoints')) + 1};
DF = zeros(1, ns); DB = zeros(1, ns); F = zeros(np, ns);
for s = 1:size(spec, 1)
    for j = 1:ns
        [Eo_j, f, info] = ddd_slowed_spectrum(spec{s, 1}, spec{s, 2}(:, j), front, particle, topt{:});
        DF(j) = DF(j) + ddd_dose(Eo_j, f, particle, n, niel);
        tail = max(tail, info.tail, 'includenan');   % NaN: not known (differential input)
        if ~infback
            [Eb, fb] = ddd_slowed_spectrum(spec{s, 1}, spec{s, 2}(:, j), back, particle, topt{:});
            DB(j) = DB(j) + ddd_dose(Eb, fb, particle, n, niel);
            f = f + interp1(Eb, fb, Eo_j, 'linear', 0);
        end
        if isempty(Eo), Eo = Eo_j; end                % common output grid for the spectra
        F(:, j) = F(:, j) + interp1(Eo_j, f, Eo, 'linear', 0);
    end
end
end
