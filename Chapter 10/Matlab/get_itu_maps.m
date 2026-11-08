function mapsDir = get_itu_maps(mapsDir, mapVersion)
%GET_ITU_MAPS Download (once) the ITU-R P.618 digital maps and add them to the path.
%   The Earth-space propagation scripts in this folder call p618PropagationLosses
%   (Satellite Communications Toolbox), which needs ITU-R digital maps:
%     - MATLAB R2026a and later: P.618-14 maps, ITURP618v14DigitalMaps.tar.gz (~350 MB)
%     - earlier releases:        P.618-13 maps, ITURDigitalMaps.tar.gz         (~70 MB)
%   The maps are derived from ITU-R Recommendations and are distributed by
%   MathWorks; they are not part of this repository. The archive's citation.txt
%   lists the Recommendations used.
%
%   get_itu_maps()                  uses <userpath>/ITU-R_maps/<version>
%   get_itu_maps(folder)            uses the given folder
%   get_itu_maps(folder, version)   forces 'v14' or 'v13'
%   mapsDir = get_itu_maps(...)     returns the folder that was added to the path
%
% Support material for A. R. Peters and M. Preindl, "Space-Based Directed Energy:
% Power Electronic Systems, Science & Solutions" (Springer Nature), Chapter 10.
% Authors: A. R. Peters and M. Preindl. License: CC BY-SA 4.0 (see LICENSE.md).
% Requires: MATLAB R2021a or later, no toolboxes. Tested with R2026b.
% Inputs: optional folder and map version (see above).
% Outputs: the folder added to the MATLAB path.

if nargin < 2 || isempty(mapVersion)
    if exist('isMATLABReleaseOlderThan', 'file') && ~isMATLABReleaseOlderThan('R2026a')
        mapVersion = 'v14';
    else
        mapVersion = 'v13';
    end
end
switch lower(mapVersion)
    case 'v14'
        archive  = 'ITURP618v14DigitalMaps.tar.gz';
        matFiles = {'iturp618v14Maps.mat'};
    case 'v13'
        archive  = 'ITURDigitalMaps.tar.gz';
        matFiles = {'maps.mat', 'p836.mat', 'p837.mat', 'p840.mat'};
    otherwise
        error('get_itu_maps:version', 'Unknown map version "%s" (use ''v14'' or ''v13'').', mapVersion);
end
url = ['https://www.mathworks.com/supportfiles/spc/P618/' archive];

% Already available on the MATLAB path?
if nargin < 1 || isempty(mapsDir)
    if all(cellfun(@(f) exist(f, 'file') == 2, matFiles))
        mapsDir = fileparts(which(matFiles{1}));
        return
    end
    base = userpath;
    if isempty(base), base = tempdir; end
    mapsDir = fullfile(base, 'ITU-R_maps', mapVersion);
end

% Download and unpack if the MAT-files are not in mapsDir yet
if ~all(cellfun(@(f) exist(fullfile(mapsDir, f), 'file') == 2, matFiles))
    if ~exist(mapsDir, 'dir'), mkdir(mapsDir); end
    tarFile = fullfile(mapsDir, archive);
    fprintf('Downloading ITU-R P.618 digital maps (%s) to %s ...\n', archive, mapsDir);
    websave(tarFile, url);
    untar(tarFile, mapsDir);
    delete(tarFile);
end
addpath(mapsDir);
end
