%% fig_flyby_velocity.m -- closest approach needed for a 5-sigma detection in a single
% flyby, vs the inspector-target relative velocity.
%
% The inspector passes the target on a straight line at constant relative speed v with
% closest-approach distance b, timed so closest approach coincides with the peak of a Van
% Allen belt crossing, and keeps the target in its boresight throughout. It uses the
% analytical t_5sigma(d) model of fig_analytical_detection_time.m (same inputs, same
% f_spec fitted to the Geant4 points).
%
% At fixed standoff the significance after time t is 5*sqrt(t/t5(d)), so for a varying
% standoff and flux the optimally combined significance is
%   S^2 = 25 * Int f(t) / t5(d(t)) dt,   d(t) = sqrt(b^2 + (v t)^2),
% where f(t) = Phi(t)/Phi_orbit_avg scales the orbit-averaged flux up to the instantaneous
% belt flux (t5 is computed for the orbit-averaged flux, and t5 ~ 1/J).
%
% Belt profile: the complete crossing in run1.AP9.output_mean_flux.txt at t = 47-75 min,
% E >= 200 MeV omnidirectional flux at 1-min cadence, normalised to the file's 128-min
% orbit average (557.4 cm^-2 s^-1 in the same integration), giving a peak f = 4.70. The
% next crossing in the file peaks at least 1.6x higher but is cut off by the end of the
% file, so the result is conservative.
%
% SHOW_MOSS = true adds the curve for MOSS-like sensors (see fig_analytical_detection_time.m).

SHOW_MOSS = true;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

%% t_5sigma(d) model, inputs as in fig_analytical_detection_time.m
A_EFF     = 9765;
D_SIM_KM  = [0.1   0.2   0.4    0.8      1.6];
T_SIM     = [4.87  52.4  668.9  13040.5  177740.4];
T_SIM_ERR = [0.1   5.3   68.5   1484.4   35542.3];
J_3D      = 160.09;
L_HALF    = 0.20;
SIG_MCS   = 1.305;
SIG_POS   = 0.612/5;
SIG_CHROM = 0.297;
K_APER    = 1.75;
ETA_TOT   = 0.99^2;
sig  = @(d) sqrt(SIG_MCS^2 + SIG_POS^2 + (SIG_CHROM*d).^2) * 1e-3;

F_REF  = 0.9;
t_ref  = t5exact(D_SIM_KM, sig(D_SIM_KM), J_3D, L_HALF, A_EFF, F_REF, K_APER, ETA_TOT);
f_i    = F_REF * sqrt(t_ref ./ T_SIM);
wgt    = 1 ./ (f_i .* (T_SIM_ERR ./ T_SIM) / 2).^2;
F_SPEC = sum(wgt .* f_i) / sum(wgt);
fprintf('F_SPEC = %.4f\n', F_SPEC);

% tabulate t5(d) once, interpolate in log-log
d_tab  = logspace(log10(0.05), log10(30), 300);                 % km
t5_tab = t5exact(d_tab, sig(d_tab), J_3D, L_HALF, A_EFF, F_SPEC, K_APER, ETA_TOT);
t5     = @(d) exp(interp1(log(d_tab), log(t5_tab), log(d), 'linear', 'extrap'));

% MOSS-like sensors: 0.09% X0 per layer, 5.7 um hit resolution
b2_290       = 1 - 1/(1 + 290/938.272)^2;
hl           = @(x) sqrt(x) .* (1 + 0.038*log(x/b2_290));
SIG_MCS_MOSS = SIG_MCS * hl(0.9e-3) / hl(3.73e-3);              % ~0.60 mrad
SIG_POS_MOSS = sqrt(2) * 5.7e-3 / 100 * 1e3;                     % mrad, 100 mm lever arm
sig_m   = @(d) sqrt(SIG_MCS_MOSS^2 + SIG_POS_MOSS^2 + (SIG_CHROM*d).^2) * 1e-3;
t5m_tab = t5exact(d_tab, sig_m(d_tab), J_3D, L_HALF, A_EFF, F_SPEC, K_APER, ETA_TOT);
t5m     = @(d) exp(interp1(log(d_tab), log(t5m_tab), log(d), 'linear', 'extrap'));

%% belt-crossing flux profile (minutes relative to its peak at t = 62 min)
PHI_AVG = 557.4;
tb_min  = -15:13;
phi_b   = [0 0 3 13 47 159 343 575 851 1182 1514 1898 2297 2505 2571 2617 2586 2397 ...
           2047 1686 1300 923 568 289 98 28 6 1 0];
f_belt  = @(t_s, scale) scale * max(0, interp1(tb_min*60, phi_b/PHI_AVG, t_s, 'pchip', 0));

%% single-flyby significance S(b, v)
S  = @(b_km, v, scale) flybySig(b_km, v, scale, t5,  f_belt, tb_min);
Sm = @(b_km, v, scale) flybySig(b_km, v, scale, t5m, f_belt, tb_min);

v_ms  = logspace(-1, 3, 120);                                    % m/s
b_max = zeros(size(v_ms));  t_obs = b_max;  b_maxm = b_max;  t_obsm = b_max;
for k = 1:numel(v_ms)
    b_max(k)  = solveB(@(b) S(b,  v_ms(k), 1));
    b_maxm(k) = solveB(@(b) Sm(b, v_ms(k), 1));
    [~, t_obs(k)]  = flybySig(b_max(k),  v_ms(k), 1, t5,  f_belt, tb_min);
    [~, t_obsm(k)] = flybySig(b_maxm(k), v_ms(k), 1, t5m, f_belt, tb_min);
end

for vv = [0.1 1 10 100]
    fprintf('v = %5.1f m/s: baseline %4.0f m (t5 %6.1f s) | MOSS %4.0f m (t5 %6.1f s)\n', vv, ...
        1e3*interp1(v_ms, b_max, vv), interp1(v_ms, t_obs, vv), 1e3*interp1(v_ms, b_maxm, vv), interp1(v_ms, t_obsm, vv));
end

%% plot
C_ALPIDE = [0.922 0.408 0.204];  C_MOSS = [0.20 0.60 0.30];
fig = pub_figure();
ax  = axes(fig); hold(ax, 'on');
plot(ax, v_ms, b_max*1e3,  '-',  'Color', C_ALPIDE, 'LineWidth', 4.5, ...
     'DisplayName', 'ALPIDE Sensors');
if SHOW_MOSS
    plot(ax, v_ms, b_maxm*1e3, '-.', 'Color', C_MOSS, 'LineWidth', 4, ...
         'DisplayName', 'MOSS Sensors');
    yT = [50 100 200 300 400 600 800 1000 1500];
else
    yT = [50 100 200 300 400 600 800];
end
set(ax, 'XScale', 'log', 'YScale', 'log');
xlim(ax, [0.1 1000]); ylim(ax, [yT(1) yT(end)]); grid(ax, 'on');
set(ax, 'XTick', [0.1 1 10 100 1000], 'XTickLabel', {'0.1','1','10','100','1000'}, ...
        'YTick', yT, 'YTickLabel', arrayfun(@num2str, yT, 'UniformOutput', false));
xlabel(ax, 'Relative Velocity  v  (m/s)');
ylabel(ax, 'Closest Approach for 5\sigma in One Flyby  (m)');

% The flyby duration needed (central 90% of the accumulated significance) is marked by
% dots along each curve; a shared right-hand axis cannot work, since at a given closest
% approach the two sensor options need different durations. With both curves shown, the
% lower (ALPIDE) curve is labelled below-left and the upper one above-right.
T_MARK = [1 10 60 600];
T_LAB  = {'1 s','10 s','1 min','10 min'};
markTimes(ax, v_ms, b_max, t_obs, T_MARK, T_LAB, C_ALPIDE, SHOW_MOSS);
if SHOW_MOSS
    markTimes(ax, v_ms, b_maxm, t_obsm, T_MARK, T_LAB, C_MOSS, false);
end
plot(ax, NaN, NaN, 'o', 'MarkerSize', 12, 'MarkerFaceColor', [0.4 0.4 0.4], ...
     'MarkerEdgeColor', 'w', 'DisplayName', 'Time for 5\sigma Significance');
legend(ax, 'Location', 'southwest');
pub_axes(ax);
pub_fill(ax);

if SHOW_MOSS
    pub_save(fig, 'flyby_velocity');
else
    pub_save(fig, 'flyby_velocity_noMOSS');
end

%% ---- local functions ----
function markTimes(ax, v, b_km, t_obs, T_MARK, T_LAB, col, below)
    % dot + label at the velocity where the curve's flyby duration equals each T_MARK;
    % label above-right of the dot, or below-left if BELOW
    ok = ~isnan(b_km) & ~isnan(t_obs);
    [tt, iu] = unique(t_obs(ok));  vv = v(ok);  vv = vv(iu);  bb = b_km(ok);  bb = bb(iu);
    for k = 1:numel(T_MARK)
        if T_MARK(k) < tt(1) || T_MARK(k) > tt(end), continue; end
        vk = exp(interp1(log(tt), log(vv), log(T_MARK(k))));
        bk = 1e3 * exp(interp1(log(tt), log(bb), log(T_MARK(k))));
        plot(ax, vk, bk, 'o', 'MarkerSize', 12, 'MarkerFaceColor', col, 'MarkerEdgeColor', 'w', ...
             'LineWidth', 1.5, 'HandleVisibility', 'off');
        if below
            text(ax, vk/1.12, bk/1.06, T_LAB{k}, 'Color', col, 'FontSize', pub_style().FS_IN, ...
                 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontName', 'Times New Roman');
        else
            text(ax, vk*1.12, bk*1.06, T_LAB{k}, 'Color', col, 'FontSize', pub_style().FS_IN, ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'FontName', 'Times New Roman');
        end
    end
end

function [s, t_obs] = flybySig(b_km, v, scale, t5, f_belt, tb_min)
    % sinh-spaced time grid: dense near closest approach, still reaches the belt edges.
    % t_obs = width of the central interval holding 90% of S^2 (5%-95% of the cumulative),
    % i.e. how long the measurement effectively lasts.
    if isnan(b_km), s = NaN; t_obs = NaN; return; end           % no 5-sigma reach >= 50 m
    tau = b_km*1e3 / v;                                          % s, closest-approach time scale
    u   = linspace(asinh(tb_min(1)*60/tau), asinh(tb_min(end)*60/tau), 6001);
    t   = tau * sinh(u);
    d   = sqrt(b_km^2 + (v*t/1e3).^2);                           % km
    g   = f_belt(t, scale) ./ t5(d) .* tau .* cosh(u);
    s   = 5 * sqrt(trapz(u, g));
    if nargout > 1
        c = cumtrapz(u, g);  c = c / c(end);
        [c, iu] = unique(c);
        t_obs = diff(interp1(c, t(iu), [0.05 0.95]));
    end
end

function b = solveB(Sfun)
    % largest b (km) with S(b) >= 5; S falls monotonically with b
    lo = 0.05;  hi = 30;
    if Sfun(lo) < 5, b = NaN; return; end
    if Sfun(hi) >= 5, b = hi; return; end
    b = exp(fzero(@(lb) log(Sfun(exp(lb))/5), log([lo hi])));
end

function [t, contrast] = t5exact(d_km, sig, J3D, Lhalf, A_eff, f_spec, K_aper, eta)
    n = max(numel(d_km), numel(sig));
    if isscalar(d_km), d_km = repmat(d_km, 1, n); end
    if isscalar(sig),  sig  = repmat(sig,  1, n); end
    t = zeros(1, n);  contrast = zeros(1, n);
    for i = 1:n
        a  = Lhalf / (d_km(i)*1e3);
        s  = sig(i);
        w  = max(a, K_aper*s);
        th = linspace(-max(12*s, 8*a), max(12*s, 8*a), 40001);
        B  = 0.5*(erf((th+a)/(sqrt(2)*s)) - erf((th-a)/(sqrt(2)*s)));
        m  = abs(th) <= w;
        R_bkg = eta * J3D * (2*w)^2 * A_eff;
        R_def = eta * J3D * A_eff * f_spec * trapz(th(m), B(m))^2;
        t(i)  = 25 * R_bkg / R_def^2;
        contrast(i) = R_def / R_bkg;
    end
end
