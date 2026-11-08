function [E, Phi] = ddd_read_spectrum(file)
%DDD_READ_SPECTRUM Fluence spectra from a file in the SCREAM input format.
%   [E, Phi] = ddd_read_spectrum(file) reads the energies E [MeV] from the first column and
%   the fluences Phi from the following columns (one spectrum per column), starting in row 5
%   (rows 1-4 are for comments). Excel (.xlsx, .xls) and delimited text files are accepted.
%   Rows without an energy are skipped; empty fluence cells are read as 0.

assert(isfile(file), 'ddd:file', 'ddd_read_spectrum: file not found: %s', file);
[~, ~, ext] = fileparts(file);
if any(strcmpi(ext, {'.xlsx', '.xls', '.xlsm'}))
    M = readmatrix(file, 'Range', 'A5');
else
    M = readmatrix(file, 'NumHeaderLines', 4, 'FileType', 'text');
end
assert(size(M, 2) >= 2, 'ddd:file', 'ddd_read_spectrum: %s has no fluence column', file);
M = M(isfinite(M(:, 1)), :);
M(~isfinite(M)) = 0;
E = M(:, 1);
Phi = M(:, 2:end);
end
