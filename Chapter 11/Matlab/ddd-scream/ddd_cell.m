function c = ddd_cell(cell, parameter)
%DDD_CELL Characteristic degradation curve of a solar cell parameter.
%   c = ddd_cell(cell, parameter) returns the coefficients of data/cells.csv for the cell
%   (exact name or a unique beginning of it, case-insensitive) and the parameter (e.g.
%   'Pmax', default) as a struct with fields
%     cell, parameter, niel (NIEL material), Cp, Dxp (proton curve), Ce, Dxe (electron curve),
%     n (electron NIEL exponent), Rep (electron-to-proton equivalency, NaN unless given),
%     source.
%   Rows given with a common C and Rep have Ce = Cp and Dxe = Dxp/Rep.
%   T = ddd_cell() returns the whole table.

persistent T
if isempty(T)
    here = fileparts(mfilename('fullpath'));
    T = readtable(fullfile(here, 'data', 'cells.csv'), 'CommentStyle', '#', 'TextType', 'string', ...
        'Delimiter', ',');
end
if nargin == 0
    c = T;
    return
end
if nargin < 2 || isempty(parameter), parameter = 'Pmax'; end
rows = strcmpi(T.cell, cell);
if ~any(rows), rows = startsWith(T.cell, cell, 'IgnoreCase', true); end
names = unique(T.cell(rows));
if isempty(names)
    error('ddd:cell', 'ddd_cell: unknown cell "%s"; known: %s', cell, strjoin(unique(T.cell), ', '));
elseif numel(names) > 1
    error('ddd:cell', 'ddd_cell: "%s" matches several cells: %s', cell, strjoin(names, ', '));
end
i = find(rows & strcmpi(T.parameter, parameter), 1);
if isempty(i)
    error('ddd:cell', 'ddd_cell: no %s curve for %s; available: %s', parameter, names, ...
        strjoin(T.parameter(rows), ', '));
end
c = struct('cell', T.cell(i), 'parameter', T.parameter(i), 'niel', T.niel(i), 'Cp', T.Cp(i), ...
    'Dxp', T.Dxp_MeV_per_g(i), 'Ce', T.Ce(i), 'Dxe', T.Dxe_MeV_per_g(i), 'n', T.n(i), ...
    'Rep', T.Rep(i), 'source', T.source(i));
if isnan(c.Ce) || isnan(c.Dxe)
    assert(~isnan(c.Rep), 'ddd:cell', 'ddd_cell: %s %s needs Ce and Dxe, or Rep', c.cell, c.parameter);
    c.Ce = c.Cp;
    c.Dxe = c.Dxp / c.Rep;
end
end
