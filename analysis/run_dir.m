function d = run_dir(STANDOFF_M, suffix)
%RUN_DIR  Folder holding one archived simulation run.
%   d = run_dir(100, '_counted')  ->  <data root>/run_100m_2layer10cm_v3_collTubeTaper_11p7deg_counted
%
% The data root is the PRAD_DATA_ROOT environment variable if it is set, otherwise the
% data/ folder at the top of this repository. Each run folder holds the CSV and stats
% files written by MAIN (see README.md), merged across chunks. Suffixes in use:
%   '_counted'               bare uranium slab, SAMPLING=direct + uranium
%   '_counted_Al'            same slab in aluminum
%   '_counted_satellite'     whole satellite with the uranium plate
%   '_counted_satelliteNoU'  whole satellite without the plate
if nargin < 2, suffix = ''; end
root = getenv('PRAD_DATA_ROOT');
if isempty(root)
    root = fullfile(fileparts(mfilename('fullpath')), '..', 'data');
end
d = fullfile(root, sprintf('run_%dm_2layer10cm_v3_collTubeTaper_11p7deg%s', STANDOFF_M, suffix));
end
