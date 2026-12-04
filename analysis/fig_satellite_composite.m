%% fig_satellite_composite.m -- whole-satellite target at 100 m in one figure:
%   (a) rendering of the satellite (../geometry/satellite_diagram.png)
%   (b) satellite without uranium: transmission map, radial density and radial T(r)
%   (c) satellite with uranium: the same three panels
% Panels (b) and (c) follow fig1_transmission_map.m, except that both maps share the colour
% range of the with-uranium map so the two rows can be compared by eye.

STANDOFF_M = 100;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
DN = load_run(STANDOFF_M, '_satelliteNoU');
DU = load_run(STANDOFF_M, '_satellite');
img = imread(fullfile(here, '..', 'geometry', 'satellite_diagram.png'));

cLo  = min(max(0, floor(DU.T_core * 20) / 20), 0.95);   % fig1's colour rule, from the with-U run
clim = [cLo, 2 - cLo];

fig = pub_figure(18, 26);
tl  = tiledlayout(fig, 6, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% (a) rendering, spans the top two rows
axR = nexttile(tl, 1, [2 2]);
image(axR, img);  axis(axR, 'image', 'off');

[axBm, axB1, axB2] = satBlock(tl, 5, DN, 'Satellite (No U)', clim);
[axCm, axC1, axC2] = satBlock(tl, 9, DU, 'Satellite + U',    clim);

pub_axes([axBm axB1 axB2 axCm axC1 axC2]);
text_xticklabels([axB1 axB2 axC1 axC2]);
axBm.XGrid = 'off';  axBm.YGrid = 'off';  axCm.XGrid = 'off';  axCm.YGrid = 'off';
fsL = get(axBm.XLabel, 'FontSize');
lbl = {'(a)', '(b)', '(c)'};  axs = [axR axBm axCm];
for k = 1:3
    title(axs(k), lbl{k}, 'FontWeight', 'bold', 'FontSize', fsL, 'Visible', 'on');
    axs(k).TitleHorizontalAlignment = 'left';
end
pub_save(fig, sprintf('satellite_composite_%dm', STANDOFF_M));

%% one row: map (tile t0, two rows tall) + density (t0+1) + T(r) (t0+3)
function [axM, ax1, ax2] = satBlock(tl, t0, D, name, clim)
    axM = nexttile(tl, t0, [2 1]);
    binMM = D.xc(2) - D.xc(1);  sigK = 7;
    kx = -ceil(3*sigK/binMM):ceil(3*sigK/binMM);
    g1 = exp(-(kx*binMM).^2 / (2*sigK^2));  G = (g1' * g1) / sum(g1)^2;
    T_smooth = conv2(D.N_sh, G, 'same') ./ max(conv2(D.N_op, G, 'same'), eps);
    imagesc(axM, D.xc, D.xc, min(T_smooth, 2), clim);
    axis(axM, 'equal', 'tight', 'xy');
    xlim(axM, [-750 750]);  ylim(axM, [-750 750]);
    colormap(axM, flipud(gray));
    hold(axM, 'on');
    plot(axM, [-D.U_HX D.U_HX D.U_HX -D.U_HX -D.U_HX], [-D.U_HY -D.U_HY D.U_HY D.U_HY -D.U_HY], ...
        ':', 'Color', [0.85 0.1 0.1], 'LineWidth', 2.5);
    hold(axM, 'off');
    cb = colorbar(axM);  cb.Label.String = 'Transmission';
    xlabel(axM, 'Horizontal Position (mm)');  ylabel(axM, 'Vertical Position (mm)');
    set(axM, 'XTick', -600:300:600, 'YTick', -600:300:600, 'Layer', 'top');

    ax1 = nexttile(tl, t0 + 1);  hold(ax1, 'on');
    plot(ax1, D.r_ctr, D.dens_op, 'b-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'Open Field');
    plot(ax1, D.r_ctr, D.dens_sh, 'r-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', name);
    ylabel(ax1, 'Proton Density (cm^{-2})');
    grid(ax1, 'on');  xlim(ax1, [0 500]);
    legend(ax1, 'Location', 'best', 'AutoUpdate', 'off');
    case_lines(ax1, D.U_HX, true);

    ax2 = nexttile(tl, t0 + 3);  hold(ax2, 'on');
    errorbar(ax2, D.r_ctr, D.Tr, D.Tr_err, 'k.-', 'LineWidth', 2, 'MarkerSize', 22, 'CapSize', 8);
    yline(ax2, 1, 'b:', 'LineWidth', 2);
    ylim(ax2, [0 1.3]);  grid(ax2, 'on');  xlim(ax2, [0 500]);
    xlabel(ax2, 'Radius From Shadow Center (mm)');
    ylabel(ax2, {'Transmission', '(Shadow / Open Counts)'});
    case_lines(ax2, D.U_HX, true);
    linkaxes([ax1 ax2], 'x');
end
