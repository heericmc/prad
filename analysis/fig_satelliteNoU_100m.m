%% fig_satelliteNoU_100m.m -- transmission map, radial density and radial T(r) for the
% satellite without its uranium plate at 100 m (layout of fig1_transmission_map.m), from
% the column-reduced files in run_dir(100, '_satelliteNoU_v2'):
%   imaging_shadow_satelliteNoU.csv      shadow, protons aimed at the satellite bus
%   imaging_shadow_satellite_direct.csv  shadow, protons that miss the bus. Taken with the
%                                        uranium plate in place; valid here because these
%                                        protons miss the bus, and the plate sits inside it.
%   imaging_open_slim.csv                open field
% Each file holds ssd0_x/y, ssd1_x/y, ssd1_ke and geo_theta only. Reconstruction as in
% load_run.m (collimator gate, 0.99^2 efficiency, 30 um pixel smear over the 100 mm lever
% arm, per-track bending correction).
%
% Normalisation: each run's counts are divided by its own n_ref, i.e. shadow rows carry
% weight w = N_REF_OP / N_REF_<stratum> and open rows weight 1. This holds because all
% three runs share src_hx_mm = 612.7 and ref_cone_deg = 1. The far-field ratio in the
% annulus NORM_R (should be ~1) is printed as a cross-check.

N_REF_BOX = 987566977;   % n_ref of the bus-aimed shadow run
N_REF_DIR =  64016711;   % n_ref of the bus-missing shadow run
N_REF_OP  = 360246555;   % n_ref of the open run
NORM_R    = [450 700];   % mm, cross-check annulus at the target plane

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

runDir = run_dir(100, '_satelliteNoU_v2');
% ---- reconstruction constants ----
STANDOFF_M = 100;  PROJ = STANDOFF_M*1e3;  U_HX = 200;  U_HY = 200;  BIN_MM = 20;
SIG_MCS_MRAD = 1.305;
gate = 11.7 + 3*SIG_MCS_MRAD*1e-3*180/pi;      % collimator gate (deg), as in load_run.m
lim   = 1000;
edges = (-lim - BIN_MM/2) : BIN_MM : (lim + BIN_MM/2);
xc    = (edges(1:end-1) + edges(2:end)) / 2;
r_edges = 0 : BIN_MM : 1000;  r_ctr = (r_edges(1:end-1) + r_edges(2:end)) / 2;

% each file: read -> reconstruct -> 2D and radial counts (one at a time, to bound memory)
files = {'imaging_shadow_satelliteNoU.csv', 'imaging_shadow_satellite_direct.csv', 'imaging_open_slim.csv'};
nref  = [N_REF_BOX, N_REF_DIR, N_REF_OP];
H2 = cell(1,3);  Hr = cell(1,3);  Hn = zeros(1,3);
for f = 1:3
    A = readSlim(fullfile(runDir, files{f}));
    rng(f);  [x, y] = backProject(A, gate, PROJ);
    fprintf('%s: %d rows, %d after gate/efficiency\n', files{f}, height(A), numel(x));
    clear A
    r = hypot(x, y);
    H2{f} = histcounts2(x, y, edges, edges)';
    Hr{f} = histcounts(r, r_edges);
    Hn(f) = sum(r >= NORM_R(1) & r < NORM_R(2));
end
w = N_REF_OP ./ nref(1:2);   % per-stratum shadow weights (open = 1)
fprintf('weights: bus-aimed %.4f, bus-missing %.4f\n', w);

% weighted shadow counts and variance, in open-run units
N_sh = w(1)*H2{1} + w(2)*H2{2};
N_op = H2{3};
Ns   = w(1)*Hr{1} + w(2)*Hr{2};
Vs   = w(1)^2*Hr{1} + w(2)^2*Hr{2};
No   = Hr{3};
nS = w(1)*Hn(1) + w(2)*Hn(2);  vS = w(1)^2*Hn(1) + w(2)^2*Hn(2);
Tann = nS / Hn(3);
fprintf('far-field cross-check (annulus %d-%d mm): T = %.4f +- %.4f\n', NORM_R, ...
    Tann, Tann*sqrt(vS/nS^2 + 1/Hn(3)));

% ---- radial profile ----
area = pi*(r_edges(2:end).^2 - r_edges(1:end-1).^2)/100;
Tr     = Ns ./ max(No, 1);
Tr_err = sqrt(Vs ./ max(No,1).^2 + Tr.^2 ./ max(No,1));
core   = r_ctr < U_HX/2;
T_core = sum(Ns(core)) / sum(No(core));
T_core_err = sqrt(sum(Vs(core))/sum(No(core))^2 + T_core^2/sum(No(core)));
fprintf('T_core (r < %d mm) = %.3f +- %.3f\n', U_HX/2, T_core, T_core_err);
fprintf('  r(mm)  T(r)    err\n');  fprintf('  %4.0f  %.3f  %.3f\n', [r_ctr; Tr; Tr_err]);

% ---- figure ----
fig = pub_figure(18, 9.5);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

axM = nexttile(tl, 1, [2 1]);
cLo = min(max(0, floor(T_core * 20) / 20), 0.95);
sigK = 7;  kx = -ceil(3*sigK/BIN_MM):ceil(3*sigK/BIN_MM);
g1 = exp(-(kx*BIN_MM).^2 / (2*sigK^2));  G = (g1' * g1) / sum(g1)^2;
T_smooth = conv2(N_sh, G, 'same') ./ max(conv2(N_op, G, 'same'), eps);
imagesc(axM, xc, xc, min(T_smooth, 2), [cLo, 2 - cLo]);
axis(axM, 'equal', 'tight', 'xy');  xlim(axM, [-750 750]);  ylim(axM, [-750 750]);
colormap(axM, flipud(gray));
hold(axM, 'on');
plot(axM, [-U_HX U_HX U_HX -U_HX -U_HX], [-U_HY -U_HY U_HY U_HY -U_HY], ...
    ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5);
hold(axM, 'off');
cb = colorbar(axM);  cb.Label.String = 'Transmission';
xlabel(axM, 'Horizontal Position (mm)');  ylabel(axM, 'Vertical Position (mm)');
set(axM, 'XTick', -600:300:600, 'YTick', -600:300:600, 'Layer', 'top');

ax1 = nexttile(tl, 2);  hold(ax1, 'on');
plot(ax1, r_ctr, No./area, 'b-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'Open Field');
plot(ax1, r_ctr, Ns./area, 'r-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'With Satellite (No U)');
ylabel(ax1, 'Proton Density (cm^{-2})');
grid(ax1, 'on');  xlim(ax1, [0 700]);
legend(ax1, 'Location', 'best', 'AutoUpdate', 'off');
case_lines(ax1, U_HX, true);

ax2 = nexttile(tl, 4);  hold(ax2, 'on');
errorbar(ax2, r_ctr, Tr, Tr_err, 'k.-', 'LineWidth', 2, 'MarkerSize', 22, 'CapSize', 8);
yline(ax2, 1, 'b:', 'LineWidth', 2);
ylim(ax2, [0 1.3]);  grid(ax2, 'on');  xlim(ax2, [0 700]);
xlabel(ax2, 'Radius From Shadow Center (mm)');
ylabel(ax2, {'Transmission', '(Shadow / Open Counts)'});
case_lines(ax2, U_HX, true);
linkaxes([ax1 ax2], 'x');

pub_axes([axM ax1 ax2]);
axM.XGrid = 'off';  axM.YGrid = 'off';
lbl = {'(a)', '(b)', '(c)'};  axs = [axM ax1 ax2];
for j = 1:3
    title(axs(j), lbl{j}, 'FontWeight', 'bold', 'FontSize', get(axs(j).XLabel, 'FontSize'));
    axs(j).TitleHorizontalAlignment = 'left';
end
pub_save(fig, 'transmission_map_100m_satelliteNoU_v2');

%% ---- local functions ----
function A = readSlim(f)
    fid = fopen(f);  names = strsplit(strtrim(fgetl(fid)), ',');
    C = textscan(fid, repmat('%f', 1, numel(names)), 'Delimiter', ',', 'CollectOutput', true);
    fclose(fid);  A = array2table(C{1}, 'VariableNames', names);
end

% collimator gate -> 0.99^2 efficiency -> 30 um smear (row-by-row draws) -> back-projection
% with bending correction
function [xs, ys] = backProject(T, gate, PROJ)
    T = T(T.geo_theta_deg <= gate, :);
    T = T(rand(height(T),1) < 0.99^2, :);
    e = (30/sqrt(12)/1e3) * randn(4, height(T))';
    x0 = T.ssd0_x_mm + e(:,1);  y0 = T.ssd0_y_mm + e(:,2);
    x1 = T.ssd1_x_mm + e(:,3);  y1 = T.ssd1_y_mm + e(:,4);
    p  = sqrt(T.ssd1_ke_MeV .* (T.ssd1_ke_MeV + 2*938.272));
    dx = -((PROJ/1e3)^2 ./ (2 * p / (299.8 * 0.1e-4))) * 1e3;
    xs = x0 - (x1 - x0)/100 * PROJ + dx;
    ys = y0 - (y1 - y0)/100 * PROJ;
end
