%% fig_proton_source.m -- the trapped-proton source (IRENE AP9, L ~ 1.4, orbit average):
%   proton_source_pad       pitch-angle distribution J(alpha), all energies and E >= 200 MeV
%   proton_source_spectrum  omnidirectional differential spectrum dPhi/dE
% Reads ../run1.AP9.output_mean_flux.txt: 128 one-minute time steps x 13 pitch angles x
% 32 energies of directional differential flux J(alpha, E) [cm^-2 s^-1 sr^-1 MeV^-1], and
% averages over the time steps.
%
% Normalisation: trapezoid integration of this file comes out ~1.23x below the reference
% Phi_omni(E >= 200 MeV) = 685.2 cm^-2 s^-1 (J_3D(90) = 160.09) used for every detection
% time in this repository, so both figures are scaled to that reference.

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

HERE  = fileparts(mfilename('fullpath'));
IRENE = fullfile(HERE, '..', 'run1.AP9.output_mean_flux.txt');
PHI_OMNI_REF = 685.2;                                          % cm^-2 s^-1, E >= 200 MeV

C_ALL  = [0 0 1];                                                % blue: all energies
C_HIGH = [1 0 0];                                                % red: E >= 200 MeV
LW     = 4;
GEQ    = char(8805);                                             % literal >=; TeX geq adds operator spacing

%% ---- parse ----
txt   = fileread(IRENE);
lines = regexp(txt, '\r\n|\n|\r', 'split');
hdr   = lines(startsWith(lines, '#') & contains(lines, 'Energy levels'));
E     = sscanf(extractAfter(hdr{1}, ':'), '%f')';
nE    = numel(E);

dat = cell2mat(cellfun(@(L) sscanf(L, '%f,')', ...
      lines(~startsWith(lines, '#') & strlength(strtrim(lines)) > 0)', 'UniformOutput', false));
mjd   = dat(:,1);  pitch = dat(:,5);  J = dat(:, 6:5+nE);
tSteps = unique(mjd);  nT = numel(tSteps);
alpha  = unique(pitch)';  nA = numel(alpha);
Jall = zeros(nT, nA, nE);                                        % [time x pitch x energy]
for it = 1:nT
    m = mjd == tSteps(it);
    [~, ia] = ismember(pitch(m), alpha);
    Jall(it, ia, :) = J(m, :);
end

aRad  = deg2rad(alpha);
m200  = E >= 200;
omni  = @(Ja) trapz(aRad, 2*pi*sin(aRad(:)) .* Ja, 1);           % [nA x nE] -> dPhi/dE [1 x nE]

% orbit average, scaled to the reference orbit-averaged Phi_omni(E >= 200 MeV)
Javg = squeeze(mean(Jall, 1));
dPhidE_avg = omni(Javg);
CORR = PHI_OMNI_REF / trapz(E(m200), dPhidE_avg(m200));
Javg = Javg * CORR;  dPhidE_avg = dPhidE_avg * CORR;
fprintf('calibration x%.4f\n', CORR);

%% ================= proton_source_pad.png =================
% 11 x 8.5 in page (pub_style.m)
padOf = @(Jt, m) trapz(E(m), Jt(:, m), 2)';                      % [nA x nE] -> J(alpha)
pad_all = padOf(Javg, true(1, nE));
pad_hi  = padOf(Javg, m200);
i90 = alpha == 90;
fprintf('J(90): all E %.0f;  E>=200 %.2f\n', pad_all(i90), pad_hi(i90));

show = alpha >= 60 & alpha <= 120;                               % J = 0 (loss cone) outside
f1 = pub_figure();
% Linear y. The two curves differ by ~64x, so each gets its own linear axis (left: all
% energies, right: E >= 200 MeV), colour-matched to its curve.
ax = axes(f1);
yyaxis(ax, 'left');
plot(ax, alpha(show), pad_all(show), '-', 'Color', C_ALL,  'LineWidth', LW, ...
     'DisplayName', 'All Energies');
ylim(ax, [0 1.1*max(pad_all(show))]);
ylabel(ax, 'J(\alpha), All Energies  (cm^{-2} s^{-1} sr^{-1})');
ax.YAxis(1).Color = C_ALL;
yyaxis(ax, 'right');
plot(ax, alpha(show), pad_hi(show),  '-', 'Color', C_HIGH, 'LineWidth', LW, ...
     'DisplayName', ['E ' GEQ ' 200 MeV']);
ylim(ax, [0 1.1*max(pad_hi(show))]);
ylabel(ax, ['J(\alpha), E ' GEQ ' 200 MeV  (cm^{-2} s^{-1} sr^{-1})']);
ax.YAxis(2).Color = C_HIGH;
set(ax, 'XTick', 60:15:120);
xlim(ax, [60 120]);  grid(ax, 'on');
ax.GridColor = [0.15 0.15 0.15];   % yyaxis otherwise tints the y grid with the left-axis colour
xlabel(ax, 'Pitch Angle  \alpha  (deg)');
legend(ax, 'Location', 'south');
pub_axes(ax);  pub_fill(ax);
pub_save(f1, 'proton_source_pad');

%% ================= proton_source_spectrum.png =================
f2 = pub_figure();
ax = axes(f2); hold(ax, 'on');
xline(ax, 200, '-', 'Color', C_HIGH, 'LineWidth', 2);
text(ax, 230, 3e5, {['E ' GEQ ' 200 MeV'], ['\Phi = ' sprintf('%.0f', PHI_OMNI_REF) ' cm^{-2} s^{-1}']}, ...
     'Color', C_HIGH, 'FontSize', pub_style().FS_IN, 'VerticalAlignment', 'top');
pos = @(y) max(y, realmin);                                      % zeros drop off the log axis
% Staircase: each IRENE interval [E_i, E_i+1] drawn flat at the mean of its endpoint
% values: the piecewise-constant pdf PrimaryGeneratorAction::SampleEnergy()
% samples above 200 MeV (trapezoid bin weights, uniform within a bin), and the shape
% whose area is the trapezoid integral that the Phi = 685 label refers to.
stepY = (dPhidE_avg(1:end-1) + dPhidE_avg(2:end)) / 2;
stepX = [E(1), repelem(E(2:end-1), 2), E(end)];
plot(ax, stepX, pos(repelem(stepY, 2)), '-', 'Color', C_ALL, 'LineWidth', LW);
set(ax, 'XScale', 'log', 'YScale', 'log', ...
        'XTick', [0.1 1 10 100 1000], 'XTickLabel', {'0.1','1','10','100','1000'}, ...
        'YTick', 10.^(-4:2:6));
xlim(ax, [0.1 2000]);  ylim(ax, [1e-5 1e6]);  grid(ax, 'on');
xlabel(ax, 'Kinetic Energy  E  (MeV)');
ylabel(ax, 'd\Phi/dE  (cm^{-2} s^{-1} MeV^{-1})');
pub_axes(ax);  pub_fill(ax);
pub_save(f2, 'proton_source_spectrum');
