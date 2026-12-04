%% fig1_transmission_map.m -- transmission map (left) with the radial proton density and
% radial transmission T(r) stacked on the right, for one standoff and target.
% Edit STANDOFF_M / TARGET and run; the figure is written to output/.

STANDOFF_M = 100;
TARGET     = '';    % '' = uranium slab, '_Al', '_satellite', '_satelliteNoU'

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

D = load_run(STANDOFF_M, TARGET);
switch TARGET
    case '_Al',           blockName = 'Aluminum';
    case '_satellite',    blockName = 'Satellite';
    case '_satelliteNoU', blockName = 'Satellite (No U)';
    otherwise,            blockName = 'Uranium';
end

% 18 x 9.5 in page for the map + two stacked radial panels (see pub_style.m)
fig = pub_figure(18, 9.5);
tl  = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- left: transmission map (spans both rows) ----
axM = nexttile(tl, 1, [2 1]);
% Colour limits [T_core, 2 - T_core], centred on T = 1 and starting at the shadow core
% (T_core = T(r < U_HX/2), rounded down to 0.05), so the full grey scale is used at every
% standoff. Capped at 0.95 for runs where the shadow is not resolved.
cLo = min(max(0, floor(D.T_core * 20) / 20), 0.95);
% Light Gaussian smoothing (sigma 7 mm, below one 20 mm bin) of the shadow and open count
% maps separately, then their ratio. The radial panels show the depth quantitatively.
binMM  = D.xc(2) - D.xc(1);
sigK   = 7;
kx     = -ceil(3*sigK/binMM):ceil(3*sigK/binMM);
g1     = exp(-(kx*binMM).^2 / (2*sigK^2));
G      = (g1' * g1) / sum(g1)^2;
T_smooth = conv2(D.N_sh, G, 'same') ./ max(conv2(D.N_op, G, 'same'), eps);
imagesc(axM, D.xc, D.xc, min(T_smooth, 2), [cLo, 2 - cLo]);
axis(axM, 'equal', 'tight', 'xy');
xlim(axM, [-750 750]);  ylim(axM, [-750 750]);
colormap(axM, flipud(gray));
% slab footprint (+-U_HX x +-U_HY), dotted outline
hold(axM, 'on');
plot(axM, [-D.U_HX D.U_HX D.U_HX -D.U_HX -D.U_HX], [-D.U_HY -D.U_HY D.U_HY D.U_HY -D.U_HY], ...
    ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5);
hold(axM, 'off');
cb = colorbar(axM);
cb.Label.String = 'Transmission';
xlabel(axM, 'Horizontal Position (mm)');
ylabel(axM, 'Vertical Position (mm)');
set(axM, 'XTick', -600:300:600, 'YTick', -600:300:600, 'Layer', 'top');

% ---- top right: radial proton density ----
ax1 = nexttile(tl, 2);  hold(ax1, 'on');
plot(ax1, D.r_ctr, D.dens_op, 'b-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'Open Field');
plot(ax1, D.r_ctr, D.dens_sh, 'r-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', ['With ' blockName]);
ylabel(ax1, 'Proton Density (cm^{-2})');
grid(ax1, 'on');  xlim(ax1, [0 500]);
legend(ax1, 'Location', 'best', 'AutoUpdate', 'off');
case_lines(ax1, D.U_HX, true);

% ---- bottom right: radial transmission T(r); shares the x axis with the panel above ----
ax2 = nexttile(tl, 4);  hold(ax2, 'on');
errorbar(ax2, D.r_ctr, D.Tr, D.Tr_err, 'k.-', 'LineWidth', 2, 'MarkerSize', 22, 'CapSize', 8);
yline(ax2, 1, 'b:', 'LineWidth', 2);
ylim(ax2, [0 1.3]);  grid(ax2, 'on');  xlim(ax2, [0 500]);
xlabel(ax2, 'Radius From Shadow Center (mm)');
ylabel(ax2, {'Transmission', '(Shadow / Open Counts)'});
case_lines(ax2, D.U_HX, true);
linkaxes([ax1 ax2], 'x');

pub_axes([axM ax1 ax2]);
text_xticklabels([ax1 ax2]);
axM.XGrid = 'off';  axM.YGrid = 'off';
% panel labels, left-aligned above each axes
lbl = {'(a)', '(b)', '(c)'};  axs = [axM ax1 ax2];
for k = 1:3
    title(axs(k), lbl{k}, 'FontWeight', 'bold', 'FontSize', get(axs(k).XLabel, 'FontSize'));
    axs(k).TitleHorizontalAlignment = 'left';
end
pub_save(fig, sprintf('transmission_map_%dm%s', STANDOFF_M, TARGET));
