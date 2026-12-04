%% fig_satelliteNoU_10m.m -- transmission map, radial density and radial T(r) for the
% satellite without its uranium plate at 10 m standoff (layout of fig1_transmission_map.m).
%
% Input, in run_dir(10, '_satelliteNoU'):
%   imaging_shadow_satelliteNoU.csv        SAMPLING=all run: every candidate fired at its
%                                          true angle, so satellite scatter-in is included
%   imaging_shadow_satelliteNoU_stats.csv
% The 12 columns used are cached on first use in cols_cache.mat (single precision) so
% later runs skip parsing the full CSV (13.5 GB for the 1.6e10-proton run).
% Reconstruction as in load_run.m (collimator gate, 0.99^2 efficiency, 30 um pixel smear
% over the 100 mm lever arm, per-track bending correction), projected 10 m.
%
% OPEN FIELD: there is no 10 m open-field run, so the open field is estimated from this
% shadow run itself: a weighted least-squares 2D polynomial (total degree OPEN_DEG) is
% fitted to the back-projected counts inside |x|,|y| <= FIT_HALF and outside
% r < FIT_RMIN (the satellite footprint), then evaluated everywhere. This works because
% at 10 m the open field is a smooth plateau and the satellite's shadow is compact
% (PSF ~13 mm); the fit residuals are printed as a check. The fit forces T = 1 outside
% FIT_RMIN, so any real satellite structure beyond FIT_RMIN is absorbed into the
% estimated open field.

FIT_RMIN = 400;   % mm, satellite footprint excluded from the open-field fit
FIT_HALF = 900;   % mm, fit box half-width (inside the +-1636 mm source plateau)
OPEN_DEG = 8;     % total polynomial degree of the open-field surface

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

runDir = run_dir(10, '_satelliteNoU');
% ---- reconstruction constants ----
STANDOFF_M = 10;  PROJ = STANDOFF_M*1e3;  U_HX = 200;  U_HY = 200;  BIN_MM = 10;
SIG_MCS_MRAD = 1.305;
gate = 11.7 + 3*SIG_MCS_MRAD*1e-3*180/pi;      % collimator gate (deg), as in load_run.m
lim   = 1000;
edges = (-lim - BIN_MM/2) : BIN_MM : (lim + BIN_MM/2);
xc    = (edges(1:end-1) + edges(2:end)) / 2;
r_edges = 0 : BIN_MM : 1000;  r_ctr = (r_edges(1:end-1) + r_edges(2:end)) / 2;

st = read_run_stats(fullfile(runDir, 'imaging_shadow_satelliteNoU_stats.csv'));
fprintf('stats: sampling=%s, n_fired=%.4g, n_ref=%d, src_hx=%.1f mm -> real-time equivalent %.2f s\n', ...
    st.sampling, st.n_fired, st.n_ref, st.src_hx_mm, st.t_real);

A = loadCols(runDir);
nRows = numel(A.ssd0_x_mm);
rng(1);  [x, y] = backProject(A, gate, PROJ);  clear A
fprintf('%d rows, %d after gate/efficiency (gate %.3f deg)\n', nRows, numel(x), gate);
r  = hypot(x, y);
N_sh = histcounts2(x, y, edges, edges)';   % rows = y, cols = x
Ns   = histcounts(r, r_edges);
clear x y r

% ---- open-field estimate: smooth 2D polynomial fitted outside the satellite ----
[XX, YY] = meshgrid(xc, xc);
RR  = hypot(XX, YY);
fitm = abs(XX) <= FIT_HALF & abs(YY) <= FIT_HALF & RR >= FIT_RMIN;
u = XX / FIT_HALF;  v = YY / FIT_HALF;     % scaled for conditioning
B = polyBasis(u(:), v(:), OPEN_DEG);
wt = 1 ./ sqrt(max(N_sh(:), 1));           % Poisson weights
coef = (B(fitm(:),:) .* wt(fitm(:))) \ (N_sh(fitm(:)) .* wt(fitm(:)));
N_op = reshape(B * coef, size(N_sh));
in_box = abs(XX) <= FIT_HALF & abs(YY) <= FIT_HALF;
N_op(~in_box) = NaN;                        % polynomial not trusted outside the fit box
pull = (N_sh(fitm) - N_op(fitm)) ./ sqrt(max(N_op(fitm), 1));
fprintf('open-field fit: %d bins, chi2/dof = %.3f, pull mean %.3f rms %.3f\n', nnz(fitm), ...
    sum(pull.^2) / (nnz(fitm) - size(B,2)), mean(pull), std(pull));
for ring = [400 500; 500 700; 700 900]'
    m = fitm & RR >= ring(1) & RR < ring(2);
    fprintf('  ring %3d-%3d mm: sum(shadow)/sum(open fit) = %.4f +- %.4f\n', ring, ...
        sum(N_sh(m)) / sum(N_op(m)), 1/sqrt(sum(N_sh(m))));
end

% ---- radial profile (open counts = fitted surface integrated over each annulus) ----
area = pi*(r_edges(2:end).^2 - r_edges(1:end-1).^2)/100;      % cm^2
% Integrate the fitted surface on a 1 mm sub-grid: assigning whole 10 mm map pixels to
% 10 mm annuli by their centres aliases (+-10% bin-to-bin ripple in T(r)).
SUB = 1;  xf = (-r_edges(end)+SUB/2) : SUB : (r_edges(end)-SUB/2);
No  = zeros(1, numel(r_ctr));
for yrow = xf
    rf = hypot(xf, yrow);  ok = rf < r_edges(end);
    dens = polyBasis(xf(ok)'/FIT_HALF, repmat(yrow/FIT_HALF, nnz(ok), 1), OPEN_DEG) * coef;  % per BIN_MM^2
    No = No + accumarray(discretize(rf(ok)', r_edges), dens * (SUB/BIN_MM)^2, [numel(r_ctr) 1])';
end
Tr     = Ns ./ No;
Tr_err = sqrt(Ns) ./ No;                    % the fit's own error is negligible (~10^5 bins per coefficient)
rmax_plot = 700;
core   = r_ctr < 50;
T_core = sum(Ns(core)) / sum(No(core));
T_core_err = sqrt(sum(Ns(core))) / sum(No(core));
fprintf('T_core (r < 50 mm) = %.3f +- %.3f\n', T_core, T_core_err);
fprintf('  r(mm)  T(r)    err\n');
sel = r_ctr <= 400;  fprintf('  %4.0f  %.3f  %.3f\n', [r_ctr(sel); Tr(sel); Tr_err(sel)]);

% ---- figure ----
fig = pub_figure(18, 9.5);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

axM = nexttile(tl, 1, [2 1]);
sigK = 7;  kx = -ceil(3*sigK/BIN_MM):ceil(3*sigK/BIN_MM);
g1 = exp(-(kx*BIN_MM).^2 / (2*sigK^2));  G = (g1' * g1) / sum(g1)^2;
N_opz = N_op;  N_opz(isnan(N_opz)) = 0;
T_smooth = conv2(N_sh, G, 'same') ./ max(conv2(N_opz, G, 'same'), eps);
cLo = 0.4;   % fixed (T_core ~ 0.1 here) so the noise on the plateau stays visible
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
pk = r_ctr <= rmax_plot;  mk = 1:2:nnz(pk);    % markers on every second 10 mm bin
plot(ax1, r_ctr(pk), No(pk)./area(pk), 'b-o', 'LineWidth', 2.5, 'MarkerSize', 6, ...
    'MarkerIndices', mk, 'DisplayName', 'Open Field (fit)');
plot(ax1, r_ctr(pk), Ns(pk)./area(pk), 'r-o', 'LineWidth', 2.5, 'MarkerSize', 6, ...
    'MarkerIndices', mk, 'DisplayName', 'With Satellite (No U)');
ylabel(ax1, 'Proton Density (cm^{-2})');
grid(ax1, 'on');  xlim(ax1, [0 rmax_plot]);
legend(ax1, 'Location', 'southeast', 'AutoUpdate', 'off');
case_lines(ax1, U_HX, true);

ax2 = nexttile(tl, 4);  hold(ax2, 'on');
errorbar(ax2, r_ctr(pk), Tr(pk), Tr_err(pk), 'k.-', 'LineWidth', 2, 'MarkerSize', 14, 'CapSize', 4);
yline(ax2, 1, 'b:', 'LineWidth', 2);
ylim(ax2, [0 1.3]);  grid(ax2, 'on');  xlim(ax2, [0 rmax_plot]);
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
pub_save(fig, 'transmission_map_10m_satelliteNoU');

%% ---- local functions ----
function A = loadCols(runDir)
    cache = fullfile(runDir, 'cols_cache.mat');
    need  = {'ssd0_x_mm','ssd0_y_mm','ssd1_x_mm','ssd1_y_mm','ssd1_ke_MeV','geo_theta_deg', ...
             'mom0_theta_deg','src_x_mm','src_y_mm','src_z_mm','birth_ke_MeV','birth_pitch_deg'};
    if ~isfile(cache)   % stream the CSV once, keeping only the needed columns
        fid = fopen(fullfile(runDir, 'imaging_shadow_satelliteNoU.csv'));
        names = strsplit(strtrim(fgetl(fid)), ',');
        fmt = repmat({'%*s'}, 1, numel(names));
        idx = cellfun(@(c) find(strcmp(names, c)), need);
        fmt(idx) = {'%f'};  [~, ord] = sort(idx);
        C = {};
        while ~feof(fid)
            blk = textscan(fid, strjoin(fmt, ''), 2e6, 'Delimiter', ',', 'EmptyValue', NaN, 'CollectOutput', true);
            C{end+1,1} = single(blk{1}); %#ok<AGROW>
        end
        fclose(fid);  M = vertcat(C{:});  clear C
        S = struct();  cn = need(ord);
        for k = 1:numel(cn), S.(cn{k}) = M(:,k); end
        save(cache, '-struct', 'S', '-v7.3');
    end
    A = load(cache, need{1:6});
end

% collimator gate -> 0.99^2 efficiency -> 30 um smear -> back-projection with bending
function [xs, ys] = backProject(A, gate, PROJ)
    keep = A.geo_theta_deg <= gate;
    keep = keep & rand(numel(keep),1) < 0.99^2;
    n  = nnz(keep);
    e  = (30/sqrt(12)/1e3) * randn(4, n)';
    x0 = double(A.ssd0_x_mm(keep)) + e(:,1);  y0 = double(A.ssd0_y_mm(keep)) + e(:,2);
    x1 = double(A.ssd1_x_mm(keep)) + e(:,3);  y1 = double(A.ssd1_y_mm(keep)) + e(:,4);
    ke = double(A.ssd1_ke_MeV(keep));
    p  = sqrt(ke .* (ke + 2*938.272));
    dx = -((PROJ/1e3)^2 ./ (2 * p / (299.8 * 0.1e-4))) * 1e3;
    xs = x0 - (x1 - x0)/100 * PROJ + dx;
    ys = y0 - (y1 - y0)/100 * PROJ;
end

% 2D polynomial basis u^i v^j, i + j <= deg
function B = polyBasis(u, v, deg)
    B = zeros(numel(u), (deg+1)*(deg+2)/2);  c = 0;
    for i = 0:deg
        for j = 0:(deg - i)
            c = c + 1;  B(:,c) = u.^i .* v.^j;
        end
    end
end
