function f = find_csv(d, base)
%FIND_CSV  Path of <base>_slim.csv in folder d if present, else <base>.csv, else ''.
% Slim files hold only the columns the transmission analysis needs (ssd0/ssd1 positions,
% ssd1_ke_MeV, geo_theta_deg) and are used for the largest runs.
f = fullfile(d, [base '_slim.csv']);
if isfile(f), return; end
f = fullfile(d, [base '.csv']);
if ~isfile(f), f = ''; end
end
