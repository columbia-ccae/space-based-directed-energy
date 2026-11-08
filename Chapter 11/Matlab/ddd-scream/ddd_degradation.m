function [r, Dd, c] = ddd_degradation(Dp, De, cell, parameter)
%DDD_DEGRADATION Remaining fraction of a cell parameter for proton and electron DDD.
%   r = ddd_degradation(Dp, De, cell) returns P/P0 of the cell (data/cells.csv) for the
%   proton displacement damage dose Dp and the 1-MeV-equivalent electron dose De [MeV/g]:
%       P/P0 = 1 - Cp*log10(1 + Dd/Dxp),   Dd = Dp + Dxp*((1 + De/Dxe)^(Ce/Cp) - 1),
%   i.e. the electron dose is converted to the proton dose that gives the same degradation
%   on the electron curve 1 - Ce*log10(1 + De/Dxe) (Messenger et al., 2010). With a common
%   C this is Dd = Dp + Rep*De, Rep = Dxp/Dxe.
%   r = ddd_degradation(Dp, De, cell, parameter) for another parameter (default 'Pmax').
%   [r, Dd, c] = ddd_degradation(...) also returns the proton-equivalent total dose Dd and the
%   coefficients (see ddd_cell). Dp and De may be arrays of the same size (or scalars).

if nargin < 4 || isempty(parameter), parameter = 'Pmax'; end
assert(all(Dp(:) >= 0) && all(De(:) >= 0), 'ddd:dose', 'ddd_degradation: doses must be >= 0');
c = ddd_cell(cell, parameter);
Dd = Dp + c.Dxp .* ((1 + De./c.Dxe).^(c.Ce/c.Cp) - 1);
r = 1 - c.Cp .* log10(1 + Dd./c.Dxp);
end
