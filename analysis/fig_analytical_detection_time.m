%% fig_analytical_detection_time.m -- analytical time to a 5-sigma detection vs standoff,
% with the Geant4 results overlaid and the neutron-spallation technique for comparison.
%
% Model: the target is a top-hat of half-width L_HALF blurred by a Gaussian PSF of angular
% width sigma(d). Counting inside an aperture of half-width w = max(a, K_APER*sigma), with
% a = L_HALF/d,
%   R_bkg = eta * J_3D * (2w)^2 * A_eff                       (open-field rate in the cell)
%   R_def = eta * J_3D * A_eff * f_spec * [Int_cell B(theta)]^2  (rate removed by the shadow)
%   t_5sigma = 25 * R_bkg / R_def^2
% where B is the blurred top-hat profile and f_spec the effective shadow depth.
%
% SHOW_MOSS = false draws the Geant4 points with labels (analytical_detection_time_noMOSS);
% SHOW_MOSS = true instead adds the same model for thinner, finer-pitch MOSS-like sensors,
% which were not simulated (analytical_detection_time).

SHOW_MOSS = false;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

%% inputs
A_EFF    = 9765;   % cm^2 of silicon: 31 x 7 staves, 0.882 x-fill x 0.938 y-fill

% Geant4 results: t_5sig from imaging_analysis.m's detection budget for the bare uranium
% slab at each standoff (calendar time, Poisson errors only).
D_SIM_KM  = [0.1   0.2   0.4    0.8      1.6];        % km
T_SIM     = [4.87  52.4  668.9  13040.5  177740.4];   % s
T_SIM_ERR = [0.1   5.3   68.5   1484.4   35542.3];    % s

J_3D    = 160.09;   % cm^-2 s^-1 sr^-1  (E >= 200 MeV, orbit-averaged, pitch angle 90 deg)
L_HALF  = 0.20;     % m, slab half-width (40 x 40 cm face)

SIG_MCS   = 1.305;   % mrad, multiple scattering
SIG_POS   = 0.612/5; % mrad, pixel term over the 100 mm lever arm
SIG_CHROM = 0.297;   % mrad per km of standoff, residual bending blur
K_APER  = 1.75;      % aperture w = max(a, K_APER*sigma_tot)
ETA_TOT = 0.99^2;    % hit efficiency, two-layer coincidence
sig  = @(d) sqrt(SIG_MCS^2 + SIG_POS^2 + (SIG_CHROM*d).^2) * 1e-3;   % rad

% f_spec fitted to the Geant4 points. t_5sig scales exactly as 1/f_spec^2 in this model
% (R_def ~ f_spec, R_bkg does not depend on it), so each point gives
%   f_i = F_REF * sqrt(t_model(F_REF) / t_sim),   sigma_f_i = f_i * (sigma_t/t_sim) / 2,
% combined as an inverse-variance weighted mean. This calibrates the model's effective
% shadow depth (opacity minus scatter-in) to the simulation, so the curve is not an
% independent check of the simulated points.
F_REF  = 0.9;
t_ref  = t5exact(D_SIM_KM, sig(D_SIM_KM), J_3D, L_HALF, A_EFF, F_REF, K_APER, ETA_TOT);
f_i    = F_REF * sqrt(t_ref ./ T_SIM);
sf_i   = f_i .* (T_SIM_ERR ./ T_SIM) / 2;
wgt    = 1 ./ sf_i.^2;
F_SPEC = sum(wgt .* f_i) / sum(wgt);
F_SPEC_ERR = 1 / sqrt(sum(wgt));
chi2   = sum(wgt .* (f_i - F_SPEC).^2);
fprintf('per-standoff f_spec: %s\n', sprintf('%.3f+-%.3f  ', [f_i; sf_i]));
fprintf('weighted mean F_SPEC = %.4f +- %.4f  (chi2 = %.2f / %d dof)\n', F_SPEC, F_SPEC_ERR, chi2, numel(f_i)-1);

d_km = logspace(log10(0.01), log10(20), 600);

t_sys = t5exact(d_km, sig(d_km),                      J_3D, L_HALF, A_EFF, F_SPEC, K_APER, ETA_TOT);
t_mom = t5exact(d_km, sqrt(SIG_MCS^2+SIG_POS^2)*1e-3, J_3D, L_HALF, A_EFF, F_SPEC, K_APER, ETA_TOT);
t_neu = 7.2*86400*(d_km/4).^2;   % neutron spallation: 7.2 days at 4 km, scaling as d^2

% MOSS-like sensors: 0.09% X0 per layer (vs 0.373%) and 5.7 um hit resolution. sigma_MCS is
% scaled from 1.305 mrad with Highland's sqrt(x/X0)*(1 + 0.038 ln(x/X0/beta^2)) at the
% 290 MeV mean of the detected spectrum; the chromatic term and f_spec are unchanged.
% Highland is approximate below 1e-3 X0.
b2_290   = 1 - 1/(1 + 290/938.272)^2;
hl       = @(x) sqrt(x) .* (1 + 0.038*log(x/b2_290));
SIG_MCS_MOSS = SIG_MCS * hl(0.9e-3) / hl(3.73e-3);          % ~0.60 mrad
SIG_POS_MOSS = sqrt(2) * 5.7e-3 / 100 * 1e3;                 % mrad, 100 mm lever arm
t_moss = t5exact(d_km, sqrt(SIG_MCS_MOSS^2 + SIG_POS_MOSS^2 + (SIG_CHROM*d_km).^2)*1e-3, ...
                 J_3D, L_HALF, A_EFF, F_SPEC, K_APER, ETA_TOT);

%% plot: 11 x 8.5 in page, 26 pt ticks / 28 pt axis labels, 18 pt inside the axes
FIG_W = 11;  FIG_H = 8.5;     % inches
FS_TICK = 26;  FS_LAB = 28;   % pt, outside the axes
FS_IN   = 18;                 % pt, inside the axes
FS_PT   = 14;                 % pt, simulation-point labels (the 1600 m one must fit inside the axes)
FONT    = 'Times New Roman';
C_PT    = [0.89 0.29 0.28];   % simulation points
C_PTLAB = [0.75 0.12 0.12];   % their labels, a shade darker
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 FIG_W FIG_H]);
set(fig, 'PaperOrientation', 'landscape', 'PaperUnits', 'inches', 'PaperPosition', [0 0 FIG_W FIG_H], ...
         'Renderer', 'painters', 'RendererMode', 'manual');
ax  = axes(fig, 'FontName', FONT, 'FontSize', FS_TICK, 'LineWidth', 1.5);
hold on;

% time reference lines, labelled just above each line at the left edge
tv  = [1 60 3600 86400 604800 30*86400];
lab = {'1 s','1 min','1 h','1 d','1 wk','1 mo'};
for k = 1:numel(tv)
    plot([10 1e5], [tv(k) tv(k)], ':', 'Color', [0.55 0.55 0.55], 'LineWidth', 1.5, ...
         'HandleVisibility', 'off');
    text(10.6, tv(k)*1.12, lab{k}, 'FontSize', FS_IN, 'Color', [0.35 0.35 0.35], 'FontName', FONT, ...
         'VerticalAlignment', 'bottom');
end

plot(d_km*1e3, t_sys, '-',  'Color', [0.922 0.408 0.204], 'LineWidth', 4.5, ...
     'DisplayName', 'Proton Radiography (Analytical Model)');
plot(d_km*1e3, t_mom, '--', 'Color', [0.290 0.565 0.722], 'LineWidth', 3, ...
     'DisplayName', 'Proton Radiography with Bending Correction (Analytical)');
if SHOW_MOSS
    plot(d_km*1e3, t_moss, '-.', 'Color', [0.20 0.60 0.30], 'LineWidth', 3, ...
         'DisplayName', 'Proton Radiography with MOSS Sensors (Analytical)');
end
plot(d_km*1e3, t_neu, ':',  'Color', 'k', 'LineWidth', 2.5, ...
     'DisplayName', 'Neutron Spallation (Danagoulian 2025)');

hPt = gobjects(0);
if ~SHOW_MOSS
    errorbar(D_SIM_KM*1e3, T_SIM, T_SIM_ERR, 'o', 'MarkerSize', 12, 'MarkerFaceColor', C_PT, ...
         'MarkerEdgeColor', 'w', 'Color', C_PT, 'LineWidth', 2, 'CapSize', 10, ...
         'DisplayName', 'Geant4 Simulation');
    % Label each point "(distance, time +- error)" to its right and slightly below, clear of
    % the curve that climbs steeply there. The 1600 m label crosses the neutron line, so it
    % gets a white backing.
    hPt = gobjects(1, numel(D_SIM_KM));
    for k = 1:numel(D_SIM_KM)
        [tv_k, te_k, un_k] = niceTime(T_SIM(k), T_SIM_ERR(k));
        % literal +- character (char 177): TeX \pm adds operator spacing around it
        lbl = sprintf('(%d m, %s %c %s %s)', round(D_SIM_KM(k)*1000), tv_k, char(177), te_k, un_k);
        h = text(D_SIM_KM(k)*1e3*1.15, T_SIM(k)/1.12, lbl, 'Color', C_PTLAB, 'FontSize', FS_PT, 'FontName', FONT, ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        if k == numel(D_SIM_KM), set(h, 'BackgroundColor', 'w', 'Margin', 1); end
        hPt(k) = h;
    end
end

set(ax, 'XScale', 'log', 'YScale', 'log', 'GridAlpha', 0.2, 'XMinorGrid', 'off', 'YMinorGrid', 'off');
% The y axis extends below 1 s (without tick labels) to leave room for the legend under the
% data; the legend is too wide to sit beside the curves.
if SHOW_MOSS
    xlim([10 9031]);  ylim([10^-4.6 1e7]);   % one more legend entry
else
    xlim([10 5000]);  ylim([1e-4 1e7]);
end
grid on;  box on;
set(ax, 'YTick', 10.^(-2:7));
set(ax, 'XTick', [10 25 50 100 200 400 800 1600 4000], 'XTickLabel', {'10','25','50','100','200','400','800','1600','4000'});
hXLabel = xlabel('Standoff Distance  d  (m)');
hYLabel = ylabel('Time to 5\sigma Detection (s)');
set([hXLabel, hYLabel], 'FontName', FONT, 'FontSize', FS_LAB);
legend('Location', 'southeast', 'FontSize', FS_IN, 'FontName', FONT);
hold off;

% stretch the plot box to 0.3 in from the right edge of the page, and lift it 0.1 in so
% the x label's descenders clear the bottom edge
set(ax, 'Units', 'inches');  p = ax.Position;
ax.Position = [p(1), p(2) + 0.1, FIG_W - 0.3 - p(1), p(4) - 0.1];

% extend the right end of the x axis until the rightmost point label (1600 m) ends GAP
% inches inside the right-hand axis line
if ~isempty(hPt)
    GAP = 0.04;  XMAX = 5000;
    for pass = 1:100
        drawnow;
        set(hPt(end), 'Units', 'inches');  e = hPt(end).Extent;   % [left bottom width height]
        set(hPt(end), 'Units', 'data');
        if e(1) + e(3) <= ax.Position(3) - GAP, break; end
        XMAX = XMAX * 1.03;  xlim([10 XMAX]);
    end
    fprintf('x-axis right end: %.0f m\n', XMAX);
end

if SHOW_MOSS
    pub_save(fig, 'analytical_detection_time');
else
    pub_save(fig, 'analytical_detection_time_noMOSS');
end

%% ---- local functions ----
function [t, contrast] = t5exact(d_km, sig, J3D, Lhalf, A_eff, f_spec, K_aper, eta)
    n = max(numel(d_km), numel(sig));
    if isscalar(d_km), d_km = repmat(d_km, 1, n); end
    if isscalar(sig),  sig  = repmat(sig,  1, n); end
    t = zeros(1, n);  contrast = zeros(1, n);
    for i = 1:n
        a  = Lhalf / (d_km(i)*1e3);            % target angular half-width (rad)
        s  = sig(i);
        w  = max(a, K_aper*s);                 % aperture half-width (rad)
        th = linspace(-max(12*s, 8*a), max(12*s, 8*a), 40001);
        B  = 0.5*(erf((th+a)/(sqrt(2)*s)) - erf((th-a)/(sqrt(2)*s)));
        m  = abs(th) <= w;
        R_bkg = eta * J3D * (2*w)^2 * A_eff;
        R_def = eta * J3D * A_eff * f_spec * trapz(th(m), B(m))^2;
        t(i)  = 25 * R_bkg / R_def^2;
        contrast(i) = R_def / R_bkg;
    end
end

% Time and error in the unit that reads naturally (s < 2 min <= min < 2 h <= h < 2 d <= days),
% both rounded to two significant figures of the error.
function [tv, te, un] = niceTime(t, e)
    if t < 120,           s = 1;     un = 's';
    elseif t < 7200,      s = 60;    un = 'min';
    elseif t < 2*86400,   s = 3600;  un = 'h';
    else,                 s = 86400; un = 'days';
    end
    t = t / s;  e = e / s;
    nd = max(0, 1 - floor(log10(e)));
    tv = sprintf('%.*f', nd, t);  te = sprintf('%.*f', nd, e);
end
