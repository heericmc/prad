%% fig_ratio_satU_vs_satNoU.m -- radial transmission ratio T_satU(r) / T_satNoU(r) at 100 m:
% the satellite with its uranium plate divided by the same satellite without it, which
% isolates what the uranium adds on top of the satellite structure.
%
% Both runs share the open-field run and the shadow run of protons that miss the satellite
% (identical files), so the open field cancels exactly (ratio = N_sh,satU / N_sh,satNoU).
% Only the satellite-hit runs are independent; the shared stratum D enters as a correlated
% term:  var R = [var U1 + R^2 var U2 + (1-R)^2 var D] / B^2.

STANDOFF_M = 100;

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

DU = load_run(STANDOFF_M, '_satellite');      % with the uranium plate (numerator)
DS = load_run(STANDOFF_M, '_satelliteNoU');   % without it (denominator)

% ---- radial ratio with the shared stratum's error correlation ----
wD = intersect(DU.w_strata, DS.w_strata);                    % weight of the shared stratum
assert(numel(wD) == 1, 'expected exactly one shared stratum weight');
iDu = DU.w_strata == wD;  iDs = DS.w_strata == wD;
A   = DU.Nr_sh;  B = DS.Nr_sh;                               % weighted shadow counts
R   = A ./ max(B, eps);
varU1 = sum(DU.w_strata(~iDu)'.^2 .* DU.Nr_strata(~iDu,:), 1);
varU2 = sum(DS.w_strata(~iDs)'.^2 .* DS.Nr_strata(~iDs,:), 1);
varD  = wD^2 * DU.Nr_strata(iDu,:);
R_err = sqrt(varU1 + R.^2 .* varU2 + (1 - R).^2 .* varD) ./ max(B, eps);
core  = DU.r_ctr < DU.U_HX/2;
R_core = sum(A(core)) / sum(B(core));
fprintf('T_core: satellite+U %.3f, satellite no U %.3f, ratio (r < %d mm) = %.3f\n', ...
    DU.T_core, DS.T_core, DU.U_HX/2, R_core);

% ---- figure ----
fig = pub_figure(10, 6.5);
ax  = axes(fig);  hold(ax, 'on');
errorbar(ax, DU.r_ctr, R, R_err, 'k.-', 'LineWidth', 2, 'MarkerSize', 22, 'CapSize', 8);
yline(ax, 1, 'b:', 'LineWidth', 2);
grid(ax, 'on');  xlim(ax, [0 700]);
binMM = DU.r_ctr(2) - DU.r_ctr(1);
ok  = DU.r_ctr > 2*binMM;            % y range from the outer bins (innermost: tiny area, large errors)
ylo = min(R(ok) - R_err(ok));  yhi = max(R(ok) + R_err(ok));  pad = 0.15*(yhi - ylo);
ylim(ax, [ylo - pad, yhi + pad]);
xlabel(ax, 'Radius From Shadow Center (mm)');
ylabel(ax, {'Transmission Ratio', '(Satellite with U / without U)'});
case_lines(ax, DU.U_HX, true);
pub_axes(ax);
pub_save(fig, sprintf('transmission_ratio_satU_vs_satNoU_%dm', STANDOFF_M));
