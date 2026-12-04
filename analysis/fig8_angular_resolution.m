%% fig8_angular_resolution.m -- tracker angular resolution: distribution of the measured
% minus the true track angle, x and y combined. Edit STANDOFF_M and run; the figure is
% written to output/.

STANDOFF_M = 100;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

D = load_run(STANDOFF_M);

fig = pub_figure();
ax  = axes(fig);
s68 = @(v) (prctile(v,84) - prctile(v,16))/2;

% Horizontal and vertical residuals have the same resolution budget, so they are combined
% into one distribution. The truth is the launch direction, while the measurement is the
% arrival direction, which the 0.1 G field has turned by d/r_g toward -x (~6 mrad at
% 1600 m). That turn is geometry, not tracker error, and the imaging reconstruction
% corrects it per track, so it is added back to the x residual here using the same
% simulated layer-1 energy.
resX_ex = D.res_exact{1};  resX_sm = D.res_smear{1};
if isfield(D.F10, 'truthKE') && numel(D.F10.truthKE) == numel(resX_sm)
    ke   = double(D.F10.truthKE);
    rg_m = sqrt(ke .* (ke + 2*938.272)) / (299.8 * 0.1e-4);     % gyroradius, m
    rotX = D.STANDOFF_M ./ rg_m * 1e3;                           % turn over the flight, mrad
    resX_ex = resX_ex + rotX;  resX_sm = resX_sm + rotX;
else
    warning('fig8:noBendCorr', 'no per-track energy for these rows; x residual not bending-corrected');
end
resExact = [resX_ex; D.res_exact{2}];
resSmear = [resX_sm; D.res_smear{2}];

% x range = median +- 6 sigma_68, so the narrow peak is not squeezed by a thin tail
med  = median(resSmear);
s68v = s68(resSmear);
xLo = med - 6*s68v;  xHi = med + 6*s68v;
e = linspace(xLo, xHi, 81);
hc = histcounts(resSmear, e);
histogram(ax, resSmear, e, 'FaceColor', D.C_OP, 'EdgeColor', 'none', 'FaceAlpha', .8, ...
    'DisplayName', 'Simulated Protons');
hold(ax, 'on');

% Resolution is quoted as sigma_68 (half-width of the central 68%) rather than a Gaussian
% fit: the residual mixes energy-dependent scattering widths with single-scatter tails, so
% a fit to the peak reads low and the plain standard deviation is dominated by the few
% per cent of >10 mrad outliers. The red curve is a reference Gaussian with
% sigma = sigma_68, centred on the median and scaled to the counts in range.
binW = e(2) - e(1);
xf = linspace(xLo, xHi, 400);
gRef = sum(hc) * binW / (sqrt(2*pi) * s68v) * exp(-(xf - med).^2 / (2*s68v^2));
plot(ax, xf, gRef, 'r--', 'LineWidth', 3, ...
    'DisplayName', sprintf('Gaussian, \\sigma_{68} = %.2f mrad', s68v));
xline(ax, med, 'r:', 'LineWidth', 2, 'HandleVisibility', 'off');
xline(ax, 0, 'k:', 'LineWidth', 1.5, 'HandleVisibility', 'off');
hold(ax, 'off');

legend(ax, 'show', 'Location', 'northeast');
xlabel(ax, ['Angle Error, Measured ' char(8722) ' True (mrad)']);   % U+2212 minus sign
xlim(ax, [xLo xHi]);
ylabel(ax, 'Number of Counts');
grid(ax, 'on');
pub_axes(ax);  pub_fill(ax);

fprintf('  sigma_68 exact %.3f | +pixel %.3f mrad | median %+.3f mrad\n', ...
    s68(resExact), s68v, med);

pub_save(fig, sprintf('angular_resolution_%dm', STANDOFF_M));
