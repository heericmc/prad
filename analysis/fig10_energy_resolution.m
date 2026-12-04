%% fig10_energy_resolution.m -- energy measurement with the strip hodoscope:
%   (a) deposited energy vs true energy, with the power-law calibration and the deposit cut
%       that stands in for E >= 200 MeV,
%   (b) the true-energy spectrum of all triggers and of those passing the cut,
%   (c) the fractional energy error of the events passing the cut.
% Edit STANDOFF_M / EDEP and run; the figure is written to output/.

STANDOFF_M = 100;

% Which strip energy to use:
%   'primary'  the primary proton's own deposit, from the normal open run (secondary
%              electrons and photons are killed in StackingAction)
%   'all'      every particle's deposit in the strip layer, from runs made with KILL_EM=0
%   'vis'      as 'all' but Birks-quenched (kB = 0.126 mm/MeV), i.e. the scintillation light
% 'all' and 'vis' read the stripx/stripy _edep_all_MeV and _vis_MeV columns from two
% open-field runs covering the full AP9 spectrum (see below).
EDEP = 'vis';

set(groot, 'defaultAxesFontName',              'Times New Roman');
set(groot, 'defaultTextFontName',              'Times New Roman');
set(groot, 'defaultLegendFontName',            'Times New Roman');
set(groot, 'defaultAxesLabelFontSizeMultiplier', 1.3);

fopts = optimoptions('lsqcurvefit', 'Display', 'off');
if strcmp(EDEP, 'primary')
    D = load_run(STANDOFF_M);
    if ~D.haveStrips
        error('fig10_energy_resolution:noStrips', 'the %d m run has no strip-hodoscope columns.', STANDOFF_M);
    end
    truthKE    = D.F10.truthKE;
    edep_total = D.F10.edep_total;
    C_OP = D.C_OP;  outSuffix = '_primary';
    w    = ones(size(truthKE));  wAbs = w;  isHi = true(size(truthKE));
else
    % The full spectrum is simulated as two energy bands: the E >= 200 MeV open run plus a
    % 30-200 MeV run (E_MIN_MEV=30 E_MAX_MEV=200; protons below ~30 MeV cannot reach the
    % second strip layer). The sub-200 MeV flux is ~7x larger, so a separate run keeps it
    % from swamping the >= 200 MeV statistics. Each event is weighted by its band's
    % real-time normalisation, w = J90_band / n_ref (both runs share the source area and
    % reference cone), scaled so the >= 200 MeV events have w = 1.
    base   = run_dir(STANDOFF_M, '_edepAll');
    strata = {base, [base '_lowE30to200']};   bands = [200 2000; 30 200];
    [Eg, J90] = irene_J90(fullfile(fileparts(mfilename('fullpath')), '..', 'run1.AP9.output_mean_flux.txt'));
    truthKE = []; edep_total = []; w = []; wAbs = []; isHi = [];
    for k = 1:numel(strata)
        d = strata{k};
        if ~isfolder(d), warning('energy band run %s missing, skipped', d); continue; end
        Te = readtable(fullfile(d, 'imaging_open.csv'));
        St = readtable(fullfile(d, 'imaging_open_stats.csv'));
        sel = Eg >= bands(k,1) & Eg <= bands(k,2);
        wk  = trapz(Eg(sel), J90(sel)) / St.n_ref;            % linear trapz, as the sampler
        % absolute rate: each event = 1/t_real triggers/s, t_real = n_ref / (J90 * Omega_ref * A_src)
        rateScale = 2*pi*(1 - cosd(St.ref_cone_deg)) * (2*St.src_hx_mm/10)^2;   % sr * cm^2
        switch EDEP
            case 'all', ek = Te.stripx_edep_all_MeV + Te.stripy_edep_all_MeV;
            case 'vis', ek = Te.stripx_vis_MeV      + Te.stripy_vis_MeV;
        end
        truthKE = [truthKE; Te.ssd1_ke_MeV];  edep_total = [edep_total; ek];
        w = [w; repmat(wk, height(Te), 1)];   wAbs = [wAbs; repmat(wk*rateScale, height(Te), 1)];   isHi = [isHi; repmat(k == 1, height(Te), 1)];
        fprintf('  band %-4d-%4d MeV: %d triggers, n_ref %d, J90 band %.1f, weight %.3g\n', ...
            bands(k,1), bands(k,2), height(Te), St.n_ref, trapz(Eg(sel), J90(sel)), wk);
    end
    isHi = logical(isHi);  w = w / w(find(isHi, 1));
    C_OP = [0.161 0.471 0.839];  outSuffix = '';  if strcmp(EDEP, 'all'), outSuffix = '_all'; end
end

% Calibration: bin by true energy, take the median deposit per bin (robust to the Landau
% tail), and fit the smooth curve edep(KE) = a*KE^-b + c through the medians, weighted by
% sqrt(bin count). Built from the >= 200 MeV band only: below ~70 MeV protons stop in the
% strips and the deposit-vs-energy curve turns over, so it cannot be inverted there.
nBins = 25;
tkC = truthKE(isHi);  edC = edep_total(isHi);
keEdges = linspace(prctile(tkC, 0.5), prctile(tkC, 99.5), nBins+1);
keCentre = (keEdges(1:end-1) + keEdges(2:end)) / 2;
edepMedian = nan(1, nBins);  binCount = zeros(1, nBins);
for b = 1:nBins
    m = tkC >= keEdges(b) & tkC < keEdges(b+1);
    binCount(b) = sum(m);
    if any(m), edepMedian(b) = median(edC(m)); end
end
good = ~isnan(edepMedian) & binCount >= 5;
calModel = @(p,x) p(1)*x.^(-p(2)) + p(3);
wts  = sqrt(binCount(good));
pcal = lsqcurvefit(@(p,x) wts.*calModel(p,x), [100, 1, 2], double(keCentre(good)), double(wts.*edepMedian(good)), ...
                    [0 0.1 0], [1e6 5 20], fopts);
keFine   = linspace(min(keCentre(good)), max(keCentre(good)), 2000);
edepFine = calModel(pcal, keFine);
[edepFineSorted, ordf] = sort(edepFine);
keFineSorted = keFine(ordf);
ke_reco = interp1(edepFineSorted, keFineSorted, edep_total, 'linear', 'extrap');
resid_frac = (ke_reco - truthKE) ./ truthKE;

% Selection cut on the measured deposit, not on true energy (which an instrument never
% sees): dE/dx falls with energy, so "E >= 200 MeV" becomes "deposit <= the calibration
% curve's value at 200 MeV".
E_CUT   = 200;
edepThr = calModel(pcal, E_CUT);
mCut    = edep_total <= edepThr;
m200    = truthKE >= E_CUT;                         % truth, for bookkeeping only

% 26 x 8.5 in page for three side-by-side panels
fig = pub_figure(26, 8.5);
tl  = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

% ---- (a) calibration: deposit vs true energy, with the deposit threshold ----
ax1 = nexttile(tl);
% Point density proportional to the real flux, capped near N_SHOW points so the vector PDF
% stays small: keep each event with probability ~ w.
N_SHOW = 30000;  rng(1);  show = rand(size(w)) < N_SHOW * w / sum(w);
scatter(ax1, truthKE(show), edep_total(show), 12, [0.6 0.6 0.6], 'filled', 'MarkerFaceAlpha', 0.35, ...
    'DisplayName', 'Simulated Protons');
hold(ax1, 'on');
plot(ax1, keFine, edepFine, 'r-', 'LineWidth', 4, ...
    'DisplayName', sprintf('Fit: %.0f\\cdotE^{-%.2f} + %.2f', pcal(1), pcal(2), pcal(3)));
yline(ax1, edepThr, 'k--', 'LineWidth', 3, ...
    'DisplayName', sprintf('Cut: %.2f MeV', edepThr));
plot(ax1, E_CUT, edepThr, 'ko', 'MarkerSize', 12, 'MarkerFaceColor', 'k', 'HandleVisibility', 'off');
ylim(ax1, [0 40]);  xlim(ax1, [0 2000]);
xlabel(ax1, 'True Proton Energy (MeV)');
ylabel(ax1, 'Energy Deposited (MeV)');
grid(ax1, 'on');  hold(ax1, 'off');
legend(ax1, 'Location', 'northeast');

% ---- (b) true-energy spectrum dN/dE as a fraction of all triggers per MeV ----
eB  = logspace(log10(20), log10(2000), 60);
ib  = discretize(truthKE, eB);
dNdE = @(sel) accumarray(ib(sel & ~isnan(ib)), wAbs(sel & ~isnan(ib)), [numel(eB)-1 1])' ./ diff(eB);
spAll = dNdE(true(size(truthKE)));
spCut = dNdE(mCut);
norm0 = sum(wAbs);  spAll = spAll / norm0;  spCut = spCut / norm0;
yl = [0.5*min(spAll(spAll>0)), 2*max(spAll)];

ax2 = nexttile(tl);
stairs(ax2, eB, [spAll spAll(end)], '-', 'Color', [0.2 0.2 0.2], 'LineWidth', 3, 'DisplayName', 'All Triggers');
hold(ax2, 'on');
stairs(ax2, eB, [spCut spCut(end)], '--', 'Color', C_OP, 'LineWidth', 3, 'DisplayName', 'After Cut');
xline(ax2, E_CUT, 'k:', 'LineWidth', 2, 'HandleVisibility', 'off');
set(ax2, 'XScale', 'log', 'YScale', 'log');  xlim(ax2, [20 2000]);  ylim(ax2, yl);
xlabel(ax2, 'True Proton Energy (MeV)');  ylabel(ax2, 'Fraction of Triggers (MeV^{-1})');
grid(ax2, 'on');  hold(ax2, 'off');  legend(ax2, 'Location', 'northeast');

% ---- (c) energy resolution of the events that pass the deposit cut ----
ax3 = nexttile(tl);
r   = resid_frac(mCut);  wr = w(mCut);
lim = prctile(abs(r), 99);
e2  = linspace(-lim, lim, 60);
ir  = discretize(r, e2);  okr = ~isnan(ir);
hc2 = accumarray(ir(okr), wr(okr), [numel(e2)-1 1])';
bc2 = (e2(1:end-1)+e2(2:end))/2;
histogram(ax3, 'BinEdges', e2, 'BinCounts', hc2, 'FaceColor', C_OP, 'EdgeColor', 'none', 'DisplayName', 'Simulated Protons');
hold(ax3, 'on');
[~, ordr] = sort(r);  wq = @(q) interp1(cumsum(wr(ordr))/sum(wr), r(ordr), q, 'nearest', 'extrap');
s68resid  = (wq(0.84) - wq(0.16))/2;
oneGauss2 = @(p,x) p(1)*exp(-(x-p(2)).^2/(2*p(3)^2));
pf2 = lsqcurvefit(oneGauss2, double([max(hc2), median(r), s68resid]), double(bc2), double(hc2), ...
                  [0 -1 0.001], [2*max(hc2) 1 1.0], fopts);
xf2 = linspace(-lim, lim, 400);
plot(ax3, xf2, oneGauss2(pf2, xf2), 'r--', 'LineWidth', 3, ...
    'DisplayName', sprintf('Gaussian Fit (\\sigma = %.1f%%)', 100*pf2(3)));
hold(ax3, 'off');
xlabel(ax3, 'Fractional Energy Error');  ylabel(ax3, 'Number of Counts (a.u.)');
grid(ax3, 'on');  legend(ax3, 'Location', 'northeast');
pub_axes([ax1 ax2 ax3]);
set(ax3, 'YTickLabel', []);
% panel labels, left-aligned above each axes
lbl = {'(a)', '(b)', '(c)'};  axs = [ax1 ax2 ax3];
for k = 1:3
    title(axs(k), lbl{k}, 'FontWeight', 'bold', 'FontSize', get(axs(k).XLabel, 'FontSize'));
    axs(k).TitleHorizontalAlignment = 'left';
end
fprintf('  total trigger rate %.1f /s (all), %.1f /s (after cut)\n', sum(wAbs), sum(wAbs(mCut)));

fprintf('  calibration fit: edep = %.1f * KE^-%.3f + %.2f MeV ; cut at %.3f MeV (E = %d MeV)\n', ...
    pcal(1), pcal(2), pcal(3), edepThr, E_CUT);
wm = @(sel, of) sum(w(sel & of)) / sum(w(of));               % flux-weighted fraction
fprintf('  triggers: true E<%d are %.1f%% of all (flux-weighted)\n', E_CUT, 100*wm(~m200, true(size(w))));
fprintf('  cut keeps %.1f%% of triggers; efficiency for true E>=%d: %.1f%%; true E<%d in sample: %.2f%%\n', ...
    100*wm(mCut, true(size(w))), E_CUT, 100*wm(mCut, m200), E_CUT, 100*wm(~m200, mCut));
for q = [0.95 0.99]   % alternative cuts: the q-quantile of deposits at 200-210 MeV
    nr = truthKE >= 200 & truthKE < 210;  thq = prctile(edep_total(nr & isHi), 100*q);  mq = edep_total <= thq;
    fprintf('  [alt cut %.2f MeV, %d%% of 200-210 MeV pass] eff E>=%d: %.1f%%; true E<%d in sample: %.2f%%\n', ...
        thq, round(100*q), E_CUT, 100*wm(mq, m200), E_CUT, 100*wm(~m200, mq));
end
fprintf('  energy resolution (after cut): sigma_68 = %.1f%% | Gaussian fit sigma = %.1f%% (n=%d)\n', ...
    100*s68resid, 100*pf2(3), sum(mCut));

pub_save(fig, sprintf('energy_resolution_%dm%s', STANDOFF_M, outSuffix));

function [E, J] = irene_J90(fname)
% Time-averaged IRENE directional flux at pitch angle 90 deg, J(E) in /cm^2/s/sr/MeV:
% the spectrum PrimaryGeneratorAction samples energies from.
fid = fopen(fname);  c = onCleanup(@() fclose(fid));
E = [];  acc = [];  n = 0;
while true
    l = fgetl(fid);  if ~ischar(l), break; end
    if startsWith(l, '#')
        if contains(l, 'Energy levels'), E = str2num(extractAfter(l, ':')); end %#ok<ST2NM>
        continue;
    end
    v = sscanf(strrep(l, ',', ' '), '%f')';
    if numel(v) >= 5 + numel(E) && abs(v(5) - 90) < 1e-6
        if isempty(acc), acc = zeros(1, numel(E)); end
        acc = acc + v(6:5+numel(E));  n = n + 1;
    end
end
J = acc / n;
end
