%% fig6_radial_transmission.m -- radial proton density (top) and radial transmission T(r)
% (bottom) about the shadow centre, bare uranium slab. Edit STANDOFF_M and run; the figure
% is written to output/.

STANDOFF_M = 100;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

D = load_run(STANDOFF_M);

% 11 x 12 in portrait page for two stacked panels sharing the x axis
fig = pub_figure(11, 12);
tl  = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

ax1 = nexttile(tl);  hold(ax1, 'on');
plot(ax1, D.r_ctr, D.dens_op, 'b-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'Open Field');
plot(ax1, D.r_ctr, D.dens_sh, 'r-o', 'LineWidth', 2.5, 'MarkerSize', 7, 'DisplayName', 'With Uranium');
ylabel(ax1, 'Proton Density (cm^{-2})');
grid(ax1, 'on');  xlim(ax1, [0 700]);
legend(ax1, 'Location', 'best', 'AutoUpdate', 'off');
case_lines(ax1, D.U_HX);

ax2 = nexttile(tl);  hold(ax2, 'on');
errorbar(ax2, D.r_ctr, D.Tr, D.Tr_err, 'k.-', 'LineWidth', 2, 'MarkerSize', 22, 'CapSize', 8);
yline(ax2, 1, 'b:', 'LineWidth', 2);
ylim(ax2, [0 1.3]);  grid(ax2, 'on');  xlim(ax2, [0 700]);
xlabel(ax2, 'Radius From Shadow Center (mm)');
ylabel(ax2, {'Transmission', '(Shadow / Open Counts)'});
hCase = case_lines(ax2, D.U_HX);
legend(ax2, hCase, 'Location', 'southeast');   % T ~ 1 at large r, so the lower right is clear
linkaxes([ax1 ax2], 'x');
pub_axes([ax1 ax2]);

pub_save(fig, sprintf('radial_transmission_%dm', STANDOFF_M));
