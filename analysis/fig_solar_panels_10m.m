%% fig_solar_panels_10m.m -- are the satellite's solar panels visible in the 10 m run of the
% satellite without its uranium plate?
%
% Panels (geometry/satellite_U.gdml): 2 x Si, 1200 x 100 x 4 mm at x = +-1000, y = 0, z = 0,
% i.e. |x| in [400, 1600], |y| < 50. 4 mm of Si is 0.93 g/cm^2 = 0.043 X0 = 0.9% of a
% nuclear interaction length, so the expected deficit is at most ~0.9% (some interactions
% still leave a triggering proton, and scattering at the satellite plane does not move the
% back-projected position).
%
% There is no 10 m open-field run, so each strip is compared with a polynomial baseline
% fitted to the counts beside it (|u| in [70, 400] mm, u = coordinate across the strip).
% Strips run along the other coordinate over [600, 1550] mm, clear of the radiator
% (x = -550..-150) and of the panel ends.
% Systematic: the illumination itself has ~0.4% structure, including a faint cross along
% x = 0 and y = 0 (the instrument's symmetry axes), and the panels lie on the y = 0 axis.
% The fair control is therefore the transposed strip (vertical, at x = 0,
% y in +-[600, 1550]): the same kind of axis, with no material. A set of null strips
% elsewhere measures the baseline scatter.
%
% Uses the cols_cache.mat written by fig_satelliteNoU_10m.m; run that script first.

set(groot, 'defaultAxesFontName', 'Times New Roman');  set(groot, 'defaultTextFontName', 'Times New Roman');
set(groot, 'defaultLegendFontName', 'Times New Roman');  set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);
runDir = run_dir(10, '_satelliteNoU');

PROJ = 10e3;  gate = 11.7 + 3*1.305e-3*180/pi;  DEG = 4;
A = load(fullfile(runDir, 'cols_cache.mat'), 'ssd0_x_mm','ssd0_y_mm','ssd1_x_mm','ssd1_y_mm','ssd1_ke_MeV','geo_theta_deg');
rng(1);  [x, y] = backProject(A, gate, PROJ);  clear A

be = -400:10:400;  bc = be(1:end-1) + 5;
% along-strip coordinate a (must lie in [600,1550]), across-strip coordinate b, strip centre b0
st = @(a, b, b0) stripT(a, b, b0, be, bc, DEG);

[TLp, sLp, hL, fL] = st(-x, y, 0);  [TRp, sRp, hR, fR] = st(x, y, 0);
[TU,  sU,  hU, fU] = st( y, x, 0);  [TD,  sD,  hD, fD] = st(-y, x, 0);   % transposed controls (x = 0 axis)
N = [];
for c0 = [-1000 -700 -400 400 700 1000]
    [T1,s1] = st(y, x, c0);  [T2,s2] = st(-y, x, c0);  [T3,s3] = st(x, y, c0);  [T4,s4] = st(-x, y, c0);
    N = [N; T1 s1; T2 s2; T3 s3; T4 s4]; %#ok<AGROW>
end
fprintf('left  panel           T = %.4f +- %.4f\n', TLp, sLp);
fprintf('right panel           T = %.4f +- %.4f\n', TRp, sRp);
fprintf('x=0 axis, y>0 (ctrl)  T = %.4f +- %.4f\n', TU, sU);
fprintf('x=0 axis, y<0 (ctrl)  T = %.4f +- %.4f\n', TD, sD);
fprintf('off-axis nulls (%d)   T mean %.4f, rms %.4f (stat %.4f)\n', size(N,1), mean(N(:,1)), std(N(:,1)), mean(N(:,2)));
Tp = mean([TLp TRp]);  Tc = mean([TU TD]);
fprintf('panels - axis control = %.4f +- %.4f stat; vs null scatter: %.1f sigma\n', Tp - Tc, ...
    0.5*sqrt(sLp^2+sRp^2+sU^2+sD^2), (Tc - Tp)/(std(N(:,1))/sqrt(2)));

% ---- map: counts / smooth reference, with the panels and bus masked out of the reference ----
B = 10;  e = -1700:B:1700;  c = e(1:end-1) + B/2;
H = histcounts2(x, y, e, e)';
[XX, YY] = meshgrid(c, c);
wgt = ~(hypot(XX, YY) < 500 | (abs(YY) < 80 & abs(XX) > 330)) & H > 0;
g = exp(-((-15:15)*B).^2/(2*50^2));  G = g'*g;
Ref = conv2(H.*wgt, G, 'same') ./ max(conv2(double(wgt), G, 'same'), eps);
s2 = exp(-((-4:4)*B).^2/(2*15^2));  S2 = s2'*s2;  S2 = S2/sum(S2(:));
Tmap = conv2(H, S2, 'same') ./ max(conv2(Ref, S2, 'same'), eps);
Tmap(Ref < 0.6*max(Ref(:))) = NaN;            % drop the falling plateau edge (normalisation unreliable)

% ---- figure ----
fig = pub_figure(18, 9.5);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
axM = nexttile(tl, 1, [2 1]);
imagesc(axM, c, c, Tmap, 'AlphaData', ~isnan(Tmap), [0.97 1.03]);
axis(axM, 'equal', 'tight', 'xy');  xlim(axM, [-1700 1700]);  ylim(axM, [-1700 1700]);
colormap(axM, flipud(gray));  set(axM, 'Color', 'w');
hold(axM, 'on');
for sgn = [-1 1]
    plot(axM, sgn*[400 1600 1600 400 400], [-50 -50 50 50 -50], ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 1.5);
    plot(axM, [-50 50 50 -50 -50], sgn*[600 600 1550 1550 600], ':', 'Color', [0.1 0.3 0.85], 'LineWidth', 1.5);
end
hold(axM, 'off');
cb = colorbar(axM);  cb.Label.String = 'Transmission (15 mm smoothing)';
xlabel(axM, 'Horizontal Position (mm)');  ylabel(axM, 'Vertical Position (mm)');
set(axM, 'XTick', -1500:750:1500, 'YTick', -1500:750:1500, 'XTickLabelRotation', 0, 'Layer', 'top');

ax1 = nexttile(tl, 2);  hold(ax1, 'on');
pPan = (hL + hR) ./ (fL + fR);  ePan = sqrt(hL + hR) ./ (fL + fR);
pCtl = (hU + hD) ./ (fU + fD);
errorbar(ax1, bc, pPan, ePan, 'k.-', 'LineWidth', 1.5, 'MarkerSize', 12, 'CapSize', 0, 'DisplayName', 'Across panels (y)');
plot(ax1, bc, pCtl, '-', 'Color', [0.1 0.3 0.85], 'LineWidth', 1.5, 'DisplayName', 'Across x = 0 axis (control)');
xline(ax1, [-50 50], 'r--', 'LineWidth', 1.5, 'HandleVisibility', 'off');
yline(ax1, 1, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5, 'HandleVisibility', 'off');
ylim(ax1, [0.975 1.02]);  xlim(ax1, [-300 300]);  grid(ax1, 'on');
xlabel(ax1, 'Position Across Strip (mm)');  ylabel(ax1, 'Counts / Baseline');
legend(ax1, 'Location', 'north', 'NumColumns', 1);

ax2 = nexttile(tl, 4);  hold(ax2, 'on');
lab = {'Left', 'Right', 'Ctrl +y', 'Ctrl -y'};
vals = [TLp TRp TU TD];  errs = [sLp sRp sU sD];
fill(ax2, [0.4 4.6 4.6 0.4], mean(N(:,1)) + std(N(:,1))*[-1 -1 1 1], [0.85 0.85 0.85], ...
    'EdgeColor', 'none', 'DisplayName', 'Off-axis nulls (mean \pm rms)');
errorbar(ax2, 1:2, vals(1:2), errs(1:2), 'o', 'Color', [0.85 0.1 0.1], 'MarkerFaceColor', [0.85 0.1 0.1], ...
    'LineWidth', 1.5, 'DisplayName', 'Solar panels');
errorbar(ax2, 3:4, vals(3:4), errs(3:4), 's', 'Color', [0.1 0.3 0.85], 'MarkerFaceColor', [0.1 0.3 0.85], ...
    'LineWidth', 1.5, 'DisplayName', 'x = 0 axis, no material');
yline(ax2, 1, ':', 'Color', [0.4 0.4 0.4], 'LineWidth', 1.5, 'HandleVisibility', 'off');
set(ax2, 'XTick', 1:4, 'XTickLabel', lab);  xlim(ax2, [0.4 4.6]);  ylim(ax2, [0.985 1.005]);  grid(ax2, 'on');
ylabel(ax2, 'Strip Transmission');
legend(ax2, 'Location', 'southoutside', 'NumColumns', 3, 'Box', 'off');

pub_axes([axM ax1 ax2]);  axM.XGrid = 'off';  axM.YGrid = 'off';
lbl = {'(a)', '(b)', '(c)'};  axs = [axM ax1 ax2];
for j = 1:3
    title(axs(j), lbl{j}, 'FontWeight', 'bold', 'FontSize', get(axs(j).XLabel, 'FontSize'));
    axs(j).TitleHorizontalAlignment = 'left';
end
set(ax2, 'XTickLabelRotation', 0);
pub_save(fig, 'solar_panels_10m_satelliteNoU');

%% ---- local functions ----
% Strip transmission: counts within |b - b0| < 50 mm over a polynomial baseline fitted to
% |b - b0| >= 70 mm, for tracks with a in [600, 1550] mm.
function [T, s, h, f] = stripT(a, b, b0, be, bc, DEG)
    m  = a >= 600 & a <= 1550;
    h  = histcounts(b(m) - b0, be);
    fm = abs(bc) >= 70;
    f  = polyval(polyfit(bc(fm), h(fm), DEG), bc);
    k  = abs(bc) < 50;
    T  = sum(h(k)) / sum(f(k));  s = sqrt(sum(h(k))) / sum(f(k));
end

% collimator gate -> 0.99^2 efficiency -> 30 um smear -> back-projection with bending
function [xs, ys] = backProject(A, gate, PROJ)
    keep = A.geo_theta_deg <= gate;  keep = keep & rand(numel(keep),1) < 0.99^2;  n = nnz(keep);
    e  = (30/sqrt(12)/1e3) * randn(4, n)';
    x0 = double(A.ssd0_x_mm(keep)) + e(:,1);  y0 = double(A.ssd0_y_mm(keep)) + e(:,2);
    x1 = double(A.ssd1_x_mm(keep)) + e(:,3);  y1 = double(A.ssd1_y_mm(keep)) + e(:,4);
    ke = double(A.ssd1_ke_MeV(keep));  p = sqrt(ke .* (ke + 2*938.272));
    dx = -((PROJ/1e3)^2 ./ (2 * p / (299.8 * 0.1e-4))) * 1e3;
    xs = x0 - (x1 - x0)/100 * PROJ + dx;  ys = y0 - (y1 - y0)/100 * PROJ;
end
