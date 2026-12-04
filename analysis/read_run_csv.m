function T = read_run_csv(fname)
%READ_RUN_CSV  Read one of the simulation's output CSVs into a table.
% Files under 300 MB are checked line by line first: any row whose field count does not
% match the header (for example two rows joined without a newline when chunk outputs were
% concatenated) is dropped and reported, since readtable would otherwise silently shift
% those values into the wrong columns. Larger files are read directly into single
% precision without that check (it would take minutes and several GB); validate their
% field counts beforehand, e.g.  awk -F, 'NR==1{n=NF;next} NF!=n' file | wc -l
info = dir(fname);
if ~isempty(info) && info.bytes > 300e6
    fprintf('  %s: %.0f MB, read directly as single precision (no row check)\n', fname, info.bytes/1e6);
    T = readBigNumericCsv(fname);
    return;
end
fid = fopen(fname, 'r');
if fid < 0, error('read_run_csv:noFile', 'cannot open %s', fname); end
header = fgetl(fid);
nCols  = numel(strfind(header, ',')) + 1;
good = {};  nBad = 0;
while true
    L = fgetl(fid);
    if ~ischar(L), break; end
    if isempty(L), continue; end
    if numel(strfind(L, ',')) + 1 == nCols
        good{end+1} = L; %#ok<AGROW>
    else
        nBad = nBad + 1;
    end
end
fclose(fid);
if nBad > 0
    fprintf('  %s: dropped %d/%d malformed rows (wrong field count)\n', fname, nBad, nBad + numel(good));
end
tmpFile = [tempname() '.csv'];
fid2 = fopen(tmpFile, 'w');
fprintf(fid2, '%s\n', header);
for k = 1:numel(good), fprintf(fid2, '%s\n', good{k}); end
fclose(fid2);
T = readtable(tmpFile);
delete(tmpFile);
end

% Every column in these CSVs is numeric (empty fields -> NaN), so a large file can be read
% straight into single precision: an 80M-row x 6-column file takes ~1.9 GB this way, where
% readtable's doubles and parsing overhead run out of memory on a 32 GB machine. Single
% precision keeps ~7 significant digits (<0.001 mm on positions, <0.01 MeV on energies).
function T = readBigNumericCsv(fname)
fid = fopen(fname, 'r');
if fid < 0, error('read_run_csv:noFile', 'cannot open %s', fname); end
names = strsplit(strtrim(fgetl(fid)), ',');
C = textscan(fid, repmat('%f32', 1, numel(names)), 'Delimiter', ',', ...
             'CollectOutput', true, 'EmptyValue', NaN);
fclose(fid);
T = array2table(C{1}, 'VariableNames', names);
end
