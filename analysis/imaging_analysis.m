%% imaging_analysis.m -- full analysis of one shadow + open-field run pair.
%
% Reads run_dir(STANDOFF_M, ['_counted' TARGET]) (see run_dir.m), applies the detector
% response, back-projects every track to the target plane, prints the 5-sigma detection
% budget and draws diagnostic figures:
%   Fig 1   transmission map T = N_shadow / N_open, and the open-field count map
%   Fig 2   deficit significance map
%   Fig 3   1D x / y count profiles through the shadow centre
%   Fig 4   layer-0 hit map in the detector frame, with the stave gaps
%   Fig 5   Gaussian-blurred top-hat fit to the shadow edge
%   Fig 6   radial transmission T(r)
%   Fig 7   measured track angles
%   Fig 8   angular resolution (measured - true direction)
%   Fig 10  strip-hodoscope energy calibration and resolution
% The publication versions of these plots are made by the fig_*.m scripts.
%
% Runs larger than STREAM_BYTES (1600 m) are streamed in blocks instead of loaded; in that
% mode the reduced figure inputs are also written to figcache.mat for load_run.m.

%% ===================== inputs =====================
STANDOFF_M = 100;   % m, must match ImagingDet::kStandoff of the run
TARGET     = '';    % '' (uranium slab) | '_Al' | '_satellite' | '_satelliteNoU'
%% ==================================================

% Tracker and collimator design (DetectorConstruction.cc)
DET_HX_MM = 527;  DET_HY_MM = 560;     % active-area half-extents (31 x 7 staves)
Y_FILL = 150/160;                      % silicon fraction along y (10 mm gap between rows)
SIG_MCS_MRAD = 1.305;                  % flux-weighted Highland multiple scattering per track
COLLIMATOR_DESIGN_DEG = 11.7;          % CollTube::kDesignDeg, on-axis acceptance half-angle

RUN_DIR = run_dir(STANDOFF_M, ['_counted' TARGET]);
if isempty(find_csv(RUN_DIR, 'imaging_shadow'))
    error('imaging_analysis:noData', 'No imaging_shadow.csv in %s', RUN_DIR);
end
if isempty(find_csv(RUN_DIR, 'imaging_open'))
    error('imaging_analysis:noOpen', 'No imaging_open.csv in %s', RUN_DIR);
end

%% geometry constants (mirror the C++)
BIN_MM = 20;
U_HX   = 200;     % slab half-widths (mm)
U_HY   = 200;
C_OP = [0.161 0.471 0.839];  C_SH = [0.922 0.408 0.204];   % plot colours (open / shadow)

A_EFF_CM2 = (2*DET_HX_MM/10) * (2*DET_HY_MM/10) * (30/34) * Y_FILL;   % silicon area

Z_SSD0 =  STANDOFF_M/2 * 1e3;
Z_URAN = -(STANDOFF_M/2 * 1e3);
PROJ   = Z_SSD0 - Z_URAN;

%% angular resolution budget
% sigma_tot = sigma_MCS (+) sigma_pos (+) sigma_chrom. The pixel term is
% sqrt(2)*(30 um/sqrt(12))/100 mm = 0.12 mrad; the chromatic term is the spread of
% magnetic bending left after the per-track correction and grows with standoff.
SIG_POS_MRAD   = 0.612 / 5;
SIG_CHROM_MRAD = 0.297 * (STANDOFF_M/1000);
SIGMA_TOT_MRAD = sqrt(SIG_MCS_MRAD^2 + SIG_POS_MRAD^2 + SIG_CHROM_MRAD^2);
sigma_src      = SIGMA_TOT_MRAD*1e-3 * PROJ;      % PSF sigma at the target plane (mm)

% Detection cell: the half-width that minimises t_5sig sits near 1.5-2 sigma_src, so the
% cell is fixed a priori at 1.75 sigma_src (never smaller than the slab) rather than
% scanned for the best value, which would bias the result.
CELL_MM      = max(U_HX, round(1.75*sigma_src));
PROF_BAND_MM = max(BIN_MM, round(0.35*sigma_src)); % transverse band for the 1D profiles

fprintf('standoff %d m | %s | sigma_tot %.2f mrad (%.0f mm) | CELL %d mm | BAND %d mm\n', ...
        STANDOFF_M, RUN_DIR, SIGMA_TOT_MRAD, sigma_src, CELL_MM, PROF_BAND_MM);

%% load
STREAM_BYTES = 6e9;
if ~isempty(getenv('PRAD_STREAM_BYTES')), STREAM_BYTES = str2double(getenv('PRAD_STREAM_BYTES')); end
shFile = find_csv(RUN_DIR, 'imaging_shadow');  opFile = find_csv(RUN_DIR, 'imaging_open');
STREAM = fileBytes(shFile) > STREAM_BYTES || fileBytes(opFile) > STREAM_BYTES;
if STREAM
    shadow = table();  open_ = table();
    fprintf('streaming mode: %s (%.1f GB), %s (%.1f GB)\n', shFile, fileBytes(shFile)/1e9, ...
        opFile, fileBytes(opFile)/1e9);
else
    shadow = read_run_csv(shFile);
    open_  = read_run_csv(opFile);
end
SLIM_OPEN = (STREAM || ~ismember('mom0_theta_deg', open_.Properties.VariableNames)) ...
            && isfile(fullfile(RUN_DIR, 'imaging_open_sample.csv'));
stSh   = read_run_stats(fullfile(RUN_DIR, 'imaging_shadow_stats.csv'));
stOp   = read_run_stats(fullfile(RUN_DIR, 'imaging_open_stats.csv'));
n_sh   = stSh.n_fired;
n_op   = stOp.n_fired;
t_op   = stOp.t_real;
SRC_HX_MM = stOp.src_hx_mm;

% The shadow measurement is two independent runs: protons that miss the target
% (imaging_shadow.csv, SAMPLING=direct) and protons aimed at it (SAMPLING=uranium, in
% imaging_shadow_uranium.csv, or imaging_shadow_blockhit.csv for the aluminum and
% satellite targets). Each shadow row carries the weight
%   w = (open-run real time) / (its own run's real time)
% so every shadow count below is in open-run units.
uBase = 'imaging_shadow_uranium';
if isempty(find_csv(RUN_DIR, uBase)), uBase = 'imaging_shadow_blockhit'; end
uFile = find_csv(RUN_DIR, uBase);

% Collimator gate: keep tracks whose measured angle (layer 0 -> 1 chord, before pixel
% smearing) is inside the collimator's design acceptance. The measured angle differs from
% the incoming direction by the tracker's own multiple scattering, so the cut is placed
% 3 sigma_MCS outside the design angle; a hard cut at the design angle would discard
% tracks that were inside the acceptance.
SIG_MCS_DEG = SIG_MCS_MRAD * 1e-3 * (180/pi);
COLLIMATOR_GATE_DEG = COLLIMATOR_DESIGN_DEG + 3 * SIG_MCS_DEG;

% detector response: 99% efficiency per Si layer (2 layers), 30 um binary pixel
PIXEL_PITCH_UM = 30;
RES_XY_MM      = PIXEL_PITCH_UM/sqrt(12)/1e3;
HIT_EFF        = 0.99;
LAYER_GAP_MM   = 100;
polarFromXY = @(gtx,gty) atand(hypot(tand(gtx), tand(gty)));
B_T = 0.1e-4;  mp = 938.272;  d_m = PROJ / 1e3;

if STREAM
    % ---- streaming path: same gate / efficiency / smear / back-projection as below ----
    if ~SLIM_OPEN
        error('imaging_analysis:streamNoSample', ...
            'streaming mode needs %s (full-column open sample for Figs 7-10)', fullfile(RUN_DIR, 'imaging_open_sample.csv'));
    end
    SP = struct('gate', COLLIMATOR_GATE_DEG, 'eff', HIT_EFF, 'res', RES_XY_MM, ...
                'gap', LAYER_GAP_MM, 'proj', PROJ, 'd_m', d_m, 'B_T', B_T, 'mp', mp, 'nKeep', 2e6);
    rng(1);
    [op.x, op.y, nOpIn, nOpGate, opSub] = streamBackproject(opFile, SP);
    [shx, shy, nShIn, nShGate, shadow] = streamBackproject(shFile, SP);   % shadow = first rows, for Fig 7
    shw = repmat(single(t_op / stSh.t_real), numel(shx), 1);
    shadow.w = repmat(t_op / stSh.t_real, height(shadow), 1);
    nU = 0;  stU = struct('t_real', NaN);
    if ~isempty(uFile)
        stU = read_run_stats(fullfile(RUN_DIR, [uBase '_stats.csv']));
        [ux, uy, nU] = streamBackproject(uFile, SP);
        shx = [shx; ux];  shy = [shy; uy];
        shw = [shw; repmat(single(t_op / stU.t_real), numel(ux), 1)];
        clear ux uy;
    else
        warning('imaging_analysis:noTargetStratum', 'no target-hit run in %s, scatter-in is missing.', RUN_DIR);
    end
    sh.x = shx;  sh.y = shy;  sh.w = shw;  clear shx shy shw;
    exact_op_x0 = opSub.exact_x0;  exact_op_y0 = opSub.exact_y0;   % Fig 4 from the first open rows
    fprintf('open %.1f s | shadow, target-missing %.1f s (%s) | shadow, target-hit %.1f s (%d rows)\n', ...
        t_op, stSh.t_real, stSh.sampling, stU.t_real, nU);
    fprintf('collimator gate (%.3f deg): shadow %d -> %d, open %d -> %d (then %.0f%% hit efficiency)\n', ...
        COLLIMATOR_GATE_DEG, nShIn, nShGate, nOpIn, nOpGate, 100*HIT_EFF^2);
    eff_ratio = (nShIn * t_op / stSh.t_real) / nOpIn;
else
    % ---- in-memory path ----
    shadow.w = repmat(t_op / stSh.t_real, height(shadow), 1);
    if ~isempty(uFile)
        stU = read_run_stats(fullfile(RUN_DIR, [uBase '_stats.csv']));
        su  = read_run_csv(uFile);
        su  = su(:, ismember(su.Properties.VariableNames, shadow.Properties.VariableNames));
        su.w = repmat(t_op / stU.t_real, height(su), 1);
        shadow = [shadow; su(:, shadow.Properties.VariableNames)];
        fprintf('open %.1f s | shadow, target-missing %.1f s (%s) | shadow, target-hit %.1f s (%d rows)\n', ...
            t_op, stSh.t_real, stSh.sampling, stU.t_real, height(su));
    elseif ~any(strcmp(stSh.sampling, {'split', 'all'}))
        warning('imaging_analysis:noTargetStratum', ...
            ['%s has a SAMPLING=%s shadow run but no target-hit run, so target scatter-in ' ...
             'and punch-through are missing from the shadow.'], RUN_DIR, stSh.sampling);
    end
    eff_ratio = sum(shadow.w) / height(open_);

    n_sh_pre = height(shadow);  n_op_pre = height(open_);
    shadow = shadow(shadow.geo_theta_deg <= COLLIMATOR_GATE_DEG, :);
    open_  = open_ (open_.geo_theta_deg  <= COLLIMATOR_GATE_DEG, :);
    fprintf('collimator gate (%.1f + 3*%.3f = %.3f deg): shadow %d -> %d, open %d -> %d\n', ...
        COLLIMATOR_DESIGN_DEG, SIG_MCS_DEG, COLLIMATOR_GATE_DEG, ...
        n_sh_pre, height(shadow), n_op_pre, height(open_));

    rng(1);
    shadow = shadow(rand(height(shadow),1) < HIT_EFF^2, :);
    open_  = open_ (rand(height(open_ ),1) < HIT_EFF^2, :);

    % keep the exact (pre-smear) angles for the Fig 8 residual and the exact hit positions
    % for Fig 4, which images where protons actually landed on the silicon
    if ~SLIM_OPEN
        exact_op_gtx = open_.geo_theta_x_deg;  exact_op_gty = open_.geo_theta_y_deg;
    end
    exact_op_x0 = open_.ssd0_x_mm;  exact_op_y0 = open_.ssd0_y_mm;

    [x0,y0,gtx,gty] = smearTrack(shadow, RES_XY_MM, LAYER_GAP_MM);
    shadow.ssd0_x_mm = x0;  shadow.ssd0_y_mm = y0;
    shadow.geo_theta_x_deg = gtx;  shadow.geo_theta_y_deg = gty;  shadow.geo_theta_deg = polarFromXY(gtx,gty);
    [x0,y0,gtx,gty] = smearTrack(open_, RES_XY_MM, LAYER_GAP_MM);
    open_.ssd0_x_mm = x0;  open_.ssd0_y_mm = y0;
    open_.geo_theta_x_deg = gtx;  open_.geo_theta_y_deg = gty;  open_.geo_theta_deg = polarFromXY(gtx,gty);

    % Back-projection to the target plane. The 0.1 G field (+y) bends each proton toward -x
    % by d^2/(2 r_g); projecting the measured (bent) direction back overshoots by that
    % amount, so it is subtracted per track using the simulated kinetic energy at layer 1
    % (USE_PER_TRACK_ENERGY = false uses one mean energy for every track instead).
    USE_PER_TRACK_ENERGY = true;
    if USE_PER_TRACK_ENERGY
        p_sh = sqrt(shadow.ssd1_ke_MeV .* (shadow.ssd1_ke_MeV + 2*mp));
        p_op = sqrt(open_.ssd1_ke_MeV  .* (open_.ssd1_ke_MeV  + 2*mp));
    else
        E_mean_MeV = 290;   % harmonic-momentum mean of the detected spectrum
        p_mean = sqrt(E_mean_MeV * (E_mean_MeV + 2*mp));
        p_sh = repmat(p_mean, height(shadow), 1);  p_op = repmat(p_mean, height(open_), 1);
    end
    dx_sh = -(d_m^2 ./ (2 * p_sh / (299.8 * B_T))) * 1e3;
    sh.x  = shadow.ssd0_x_mm - tand(shadow.geo_theta_x_deg)*PROJ + dx_sh;
    sh.y  = shadow.ssd0_y_mm - tand(shadow.geo_theta_y_deg)*PROJ;
    sh.w  = shadow.w;
    dx_op = -(d_m^2 ./ (2 * p_op / (299.8 * B_T))) * 1e3;
    op.x  = open_.ssd0_x_mm - tand(open_.geo_theta_x_deg)*PROJ + dx_op;
    op.y  = open_.ssd0_y_mm - tand(open_.geo_theta_y_deg)*PROJ;
end

% The target is far too small to change the global trigger rate, only the rate inside its
% own shadow, so the weighted shadow/open trigger ratio should be close to 1. A large
% deviation points to missing or corrupted rows rather than a real shadow.
if abs(eff_ratio - 1) > 0.10
    warning('imaging_analysis:globalEffGap', ...
        ['shadow/open global trigger ratio = %.3f, more than 10%% from 1. Check the run ' ...
         'for missing rows before trusting T and t_5sig.'], eff_ratio);
end

%% source-plane flatness
% Tracks launched near the edge of the finite source plane can back-project outside it,
% and nothing outside blurs back in, so the reconstructed open field droops toward the
% edges. This biases t_5sig upward (T is unaffected since both runs share it).
cen        = 0.30 * CELL_MM;
dens_cell  = sum(abs(op.x)<CELL_MM & abs(op.y)<CELL_MM) / (2*CELL_MM)^2;
dens_cen   = sum(abs(op.x)<cen     & abs(op.y)<cen)     / (2*cen)^2;
flatness   = dens_cell / dens_cen;
miss_pct   = 100 * (1 - flatness);
fprintf('\nsource flatness (source half-width %.0f vs cell %.0f mm): %.3f -> %.1f%% lost, t_5sig x%.2f\n', ...
        SRC_HX_MM, CELL_MM, flatness, miss_pct, 1/flatness);
if miss_pct > 1.0
    warning('imaging_analysis:sourceEdge', 'source plane too small: %.1f%% lost.', miss_pct);
end

%% detection budget
% t_now is the real exposure time of the open run (from its n_ref count). The deficit
% significance in the +-CELL_MM cell is (1 - T)*sqrt(N_open), and it grows as sqrt(t), so
% t_5sig = t_now * (5/sigma_now)^2. BELT_PEAK converts the orbit-averaged (calendar) time
% to time spent at the peak of a belt crossing.
A_SRC_CM2 = (2*SRC_HX_MM/10)^2;
BELT_PEAK = 7.4;
t_now = t_op;

Nop_c   = sum(abs(op.x)<CELL_MM & abs(op.y)<CELL_MM);
inCell  = abs(sh.x)<CELL_MM & abs(sh.y)<CELL_MM;
Nsh_c   = sum(double(sh.w(inCell)));          % open-run units (w may be single)
Vsh_c   = sum(double(sh.w(inCell)).^2);       % variance of the weighted count
T_c     = Nsh_c / max(Nop_c, eps);
sigma_now = (1 - T_c) * sqrt(Nop_c);
t_5sig    = t_now * (5 / max(sigma_now, eps))^2;

% Poisson (counting) error only; the absolute-flux systematic is not included.
Dc      = Nop_c - Nsh_c;
dt_dNop = 25*t_now*(1/Dc^2 - 2*Nop_c/Dc^3);
dt_dNsh = 25*t_now*(2*Nop_c/Dc^3);
t5_stat = sqrt(dt_dNop^2*Nop_c + dt_dNsh^2*Vsh_c);
sig_T   = T_c * sqrt(Vsh_c/max(Nsh_c,eps)^2 + 1/Nop_c);

fprintf('\n=== detection budget (+-%d mm cell) ===\n', CELL_MM);
fprintf('  Si area (built): %.0f cm^2  (illuminated source aperture: %.0f cm^2)\n', A_EFF_CM2, A_SRC_CM2);
fprintf('  fired (open)   : %.3g\n', n_op);
fprintf('  centre counts  : open %d  shadow %.0f  -> T = %.3f +/- %.3f\n', Nop_c, round(Nsh_c), T_c, sig_T);
fprintf('  obs time now   : %.1f s\n', t_now);
fprintf('  sigma now      : %.1f\n', sigma_now);
fprintf('  t_5sig calendar: %.1f +/- %.1f s (Poisson only; flux syst not included)\n', t_5sig, t5_stat);
fprintf('  t_5sig in belt : %.1f +/- %.1f s\n', t_5sig/BELT_PEAK, t5_stat/BELT_PEAK);

%% source-plane 2D histograms
max_bend_mm = (d_m^2 / (2 * 214937)) * 1e3;       % 214937 mm = r_g of a 200 MeV proton in 0.1 G
edges_lim   = ceil((SRC_HX_MM + max_bend_mm + 3*sigma_src) / BIN_MM + 1) * BIN_MM;
edges = (-edges_lim - BIN_MM/2) : BIN_MM : (edges_lim + BIN_MM/2);
xc    = (edges(1:end-1) + edges(2:end)) / 2;
N_sh  = whist2(sh.x, sh.y, sh.w, edges)';
N_op  = hist2chunk(op.x, op.y, edges)';
T     = N_sh ./ max(N_op, 0.5);
Sig   = (N_op - N_sh) ./ sqrt(max(N_op, 1));

%% Fig 1: transmission + open maps
figure(1); clf;
ax1 = subplot(1,2,1);
imagesc(xc, xc, min(T,2), [0 1.5]);  axis equal tight xy;  colormap(ax1, flipud(gray));  colorbar;
xlabel('x_{src} (mm)');  ylabel('y_{src} (mm)');  title('T = N_{sh}/N_{op}');
ax2 = subplot(1,2,2);
imagesc(xc, xc, N_op);  axis equal tight xy;  colormap(ax2, hot);  colorbar;
xlabel('x_{src} (mm)');  ylabel('y_{src} (mm)');  title('N_{op}');

%% Fig 2: significance map
figure(2); clf;
imagesc(xc, xc, max(Sig,0), [0 20]);  axis equal tight xy;  colormap(hot);  colorbar;
xlabel('x_{src} (mm)');  ylabel('y_{src} (mm)');  title('\sigma');

%% Fig 3: 1D profiles, summed over a band |y| (or |x|) <= PROF_BAND_MM
figure(3); clf;
band3 = abs(xc) <= PROF_BAND_MM;
subplot(2,1,1);
plot(xc, sum(N_op(band3,:),1), 'b', xc, sum(N_sh(band3,:),1), 'r', 'LineWidth', 1.5);
xline(-U_HX,'r--');  xline(U_HX,'r--');
xlabel('x_{src} (mm)');  ylabel('counts');  legend('N_{op}','N_{sh}');
subplot(2,1,2);
plot(xc, sum(N_op(:,band3),2), 'b', xc, sum(N_sh(:,band3),2), 'r', 'LineWidth', 1.5);
xline(-U_HY,'r--');  xline(U_HY,'r--');
xlabel('y_{src} (mm)');  ylabel('counts');  legend('N_{op}','N_{sh}');

%% Fig 4: layer-0 hit map, detector frame (open run)
% The 2D map uses 10 mm bins (2 mm would hold < 1 count per pixel); the stave gaps
% (4 mm in x, 10 mm in y) are resolved instead in 1D projections with 2 mm bins.
DET_BIN_MM  = 10;
PROJ_BIN_MM = 2;

% The detector is offset in x by its bending alignment shift; centre on the mean hit.
det_cx = mean(exact_op_x0);  det_cy = mean(exact_op_y0);
loc_x = exact_op_x0 - det_cx;  loc_y = exact_op_y0 - det_cy;
det_lim_x = ceil((DET_HX_MM + 20)/DET_BIN_MM)*DET_BIN_MM;
det_lim_y = ceil((DET_HY_MM + 20)/DET_BIN_MM)*DET_BIN_MM;
det_x_edges = -det_lim_x : DET_BIN_MM : det_lim_x;
det_y_edges = -det_lim_y : DET_BIN_MM : det_lim_y;
det_xc = (det_x_edges(1:end-1)+det_x_edges(2:end))/2;
det_yc = (det_y_edges(1:end-1)+det_y_edges(2:end))/2;
H = histcounts2(loc_x, loc_y, det_x_edges, det_y_edges)';

% expected gap centres from the stave pitch (mirrors the C++ tiling)
STAVE_PITCH_X = 34;  SI_W_X = 30;      % 4 mm gap over the cold-plate legs
STAVE_PITCH_Y = 160; SI_W_Y = 150;     % 10 mm carbon-fibre row gap
gx = (0.5:1:ceil(DET_HX_MM/STAVE_PITCH_X)) * STAVE_PITCH_X;  gx = [-fliplr(gx) gx];
gy = (0.5:1:ceil(DET_HY_MM/STAVE_PITCH_Y)) * STAVE_PITCH_Y;  gy = [-fliplr(gy) gy];
gx = gx(abs(gx) <= DET_HX_MM);  gy = gy(abs(gy) <= DET_HY_MM);

figure(4); clf;
subplot(2,2,[1 3]);
imagesc(det_xc, det_yc, H);  axis equal tight xy;  colormap(hot);  colorbar;  hold on;
rectangle('Position', [-DET_HX_MM -DET_HY_MM 2*DET_HX_MM 2*DET_HY_MM], ...
          'EdgeColor', 'cyan', 'LineWidth', 1.5, 'LineStyle', '--');  hold off;
xlabel('x_{local} (mm)');  ylabel('y_{local} (mm)');
title(sprintf('SSD0 hits (open), %d mm bins', DET_BIN_MM), 'FontSize', 10);

pe_x = -det_lim_x : PROJ_BIN_MM : det_lim_x;
pe_y = -det_lim_y : PROJ_BIN_MM : det_lim_y;
subplot(2,2,2);
histogram(loc_x, pe_x, 'FaceColor', C_OP, 'EdgeColor','none');  hold on;
xline(gx, 'Color', [0 .6 .8 .35]);  hold off;  grid on;  box on;
xlim([-DET_HX_MM DET_HX_MM]);  ylim([0 inf]);
xlabel('x_{local} (mm)');  ylabel('hits');
title(sprintf('x projection, %d mm bins (4 mm gaps)', PROJ_BIN_MM), 'FontSize', 10);

subplot(2,2,4);
histogram(loc_y, pe_y, 'FaceColor', C_OP, 'EdgeColor','none');  hold on;
xline(gy, 'Color', [0 .6 .8 .35]);  hold off;  grid on;  box on;
xlim([-DET_HY_MM DET_HY_MM]);  ylim([0 inf]);
xlabel('y_{local} (mm)');  ylabel('hits');
title(sprintf('y projection, %d mm bins (10 mm gaps)', PROJ_BIN_MM), 'FontSize', 10);
sgtitle('Fig 4 -- SSD0 hits, detector frame', 'FontWeight','bold');

% Gap check: a proton landing in a gap leaves no hit in that layer and cannot trigger, so
% every recorded hit should sit on silicon. A fraction below 1 means the frame is
% misaligned, not that protons pass through the gaps.
tol  = 1e-3;
in_x = abs(mod(loc_x + STAVE_PITCH_X/2, STAVE_PITCH_X) - STAVE_PITCH_X/2) <= SI_W_X/2 + tol;
in_y = abs(mod(loc_y + STAVE_PITCH_Y/2, STAVE_PITCH_Y) - STAVE_PITCH_Y/2) <= SI_W_Y/2 + tol;
fprintf('\n=== Fig 4: dead-strip check (%d hits, frame dx = %.4f mm) ===\n', ...
        numel(loc_x), det_cx);
fprintf('  fraction on silicon, x: %.6f   y: %.6f   (both must be 1)\n', mean(in_x), mean(in_y));
fprintf('  hits inside a gap     : %d\n', sum(~in_x | ~in_y));
fprintf('  stave columns hit     : %d of %d\n', ...
        numel(unique(round((loc_x)/STAVE_PITCH_X))), round(2*DET_HX_MM/STAVE_PITCH_X));
fprintf('  stave rows hit        : %d of %d\n', ...
        numel(unique(round((loc_y)/STAVE_PITCH_Y))), round(2*DET_HY_MM/STAVE_PITCH_Y));

%% Fig 5: Gaussian-blurred top-hat fit to the shadow edge
% When the shadow is resolved (sigma_src < U_HX) the edge steepness constrains sigma
% independently of the central depth A, so both are free. Otherwise depth and width are
% degenerate and A is pinned to A_FIX = 0.89 (0.99 opacity x (1 - 10% scatter-in)).
band  = abs(xc) <= PROF_BAND_MM;
Sx_sh = sum(N_sh(band,:),1);   Sx_op = sum(N_op(band,:),1);
Sy_sh = sum(N_sh(:,band),2)';  Sy_op = sum(N_op(:,band),2)';
T_x5 = Sx_sh ./ max(Sx_op, 0.5);
T_y5 = Sy_sh ./ max(Sy_op, 0.5);
gauss_tophat = @(p, x, L) p(1) - p(2)/2 .* ...
    (erf((x - p(3) + L)./(sqrt(2)*p(4))) - erf((x - p(3) - L)./(sqrt(2)*p(4))));
A_FIX = 0.89;
RESOLVED = sigma_src < U_HX;
if RESOLVED,  lbA = 0.3;    ubA = 1.0;
else,         lbA = A_FIX;  ubA = A_FIX;  end
p0 = [1.0, A_FIX,    0.0, sigma_src];
lb = [0.5, lbA, -200.0, 0.1*sigma_src];
ub = [1.5, ubA,  200.0, 4.0*sigma_src];
fopts  = optimoptions('lsqcurvefit', 'Display', 'off');
mask_x = abs(xc) < 900 & Sx_op > 0.20*max(Sx_op);
mask_y = abs(xc) < 900 & Sy_op > 0.20*max(Sy_op);
px5 = lsqcurvefit(@(p,x) gauss_tophat(p,x,U_HX), double(p0), double(xc(mask_x)), double(T_x5(mask_x)), double(lb), double(ub), fopts);
py5 = lsqcurvefit(@(p,x) gauss_tophat(p,x,U_HY), double(p0), double(xc(mask_y)), double(T_y5(mask_y)), double(lb), double(ub), fopts);
xlim5   = 1.15 * max(abs(xc(mask_x)));
x5_fine = linspace(-xlim5, xlim5, 2000);

figure(5); clf;
subplot(2,1,1);
plot(xc(mask_x), T_x5(mask_x), 'k.', 'MarkerSize', 7);  hold on;
plot(x5_fine, gauss_tophat(px5, x5_fine, U_HX), 'b-', 'LineWidth', 2);
xline(-U_HX,'k:');  xline(U_HX,'k:');  hold off;
ylim([0 1.35]);  xlim([-xlim5 xlim5]);  grid on;
xlabel('x_{src} (mm)');  ylabel('T');
title(sprintf('x: \\sigma_{fit} = %.0f mm (%.2f mrad), A = %.2f', px5(4), px5(4)/PROJ*1e3, px5(2)));
subplot(2,1,2);
plot(xc(mask_y), T_y5(mask_y), 'k.', 'MarkerSize', 7);  hold on;
plot(x5_fine, gauss_tophat(py5, x5_fine, U_HY), 'b-', 'LineWidth', 2);
xline(-U_HY,'k:');  xline(U_HY,'k:');  hold off;
ylim([0 1.35]);  xlim([-xlim5 xlim5]);  grid on;
xlabel('y_{src} (mm)');  ylabel('T');
title(sprintf('y: \\sigma_{fit} = %.0f mm (%.2f mrad), A = %.2f', py5(4), py5(4)/PROJ*1e3, py5(2)));

if RESOLVED
    fprintf('\n=== Fig 5: edge fit (A free: sigma_src %.0f < U_HX %.0f mm) ===\n', sigma_src, U_HX);
else
    fprintf('\n=== Fig 5: edge fit (A pinned %.2f: sigma_src %.0f >= U_HX %.0f mm) ===\n', A_FIX, sigma_src, U_HX);
end
fprintf('  x: sigma_fit %.2f mrad | A %.2f | sigma_tot %.2f mrad | ratio %.2f\n', ...
    px5(4)/PROJ*1e3, px5(2), SIGMA_TOT_MRAD, px5(4)/sigma_src);
fprintf('  y: sigma_fit %.2f mrad | A %.2f | sigma_tot %.2f mrad | ratio %.2f\n', ...
    py5(4)/PROJ*1e3, py5(2), SIGMA_TOT_MRAD, py5(4)/sigma_src);

%% Fig 6: radial transmission
r_sh = hypot(sh.x, sh.y);  r_op = hypot(op.x, op.y);
r_edges = 0 : BIN_MM : ceil((U_HX*sqrt(2) + 3*sigma_src)/BIN_MM)*BIN_MM;
r_ctr   = (r_edges(1:end-1)+r_edges(2:end))/2;
Nr_sh = whist1(r_sh, sh.w, r_edges);
Vr_sh = whist1(r_sh, sh.w.^2, r_edges);
Nr_op = hist1chunk(r_op, r_edges);
Tr     = Nr_sh ./ max(Nr_op, 1);
Tr_err = sqrt(Vr_sh ./ max(Nr_op,1).^2 + Tr.^2 ./ max(Nr_op,1));
core   = r_ctr < U_HX/2;
T_core = sum(Nr_sh(core)) / max(sum(Nr_op(core)), 1);
area_cm2 = pi * (r_edges(2:end).^2 - r_edges(1:end-1).^2) / 100;
dens_op = Nr_op ./ area_cm2;  dens_sh = Nr_sh ./ area_cm2;

figure(6); clf;
subplot(2,1,1);
plot(r_ctr, dens_op, 'b-o', r_ctr, dens_sh, 'r-o', 'LineWidth', 1.2, 'MarkerSize', 3);
xline(U_HX,'k--');  xline(U_HX*sqrt(2),'k:');
xlabel('r (mm)');  ylabel('density (cm^{-2})');  legend('open','shadow');  grid on;
subplot(2,1,2);
errorbar(r_ctr, Tr, Tr_err, 'k.-', 'LineWidth', 1, 'MarkerSize', 10);
yline(1,'b:');  xline(U_HX,'k--');  xline(U_HX*sqrt(2),'k:');  ylim([0 1.3]);  grid on;
xlabel('r (mm)');  ylabel('T(r)');
title(sprintf('T(r<%d mm) = %.3f', round(U_HX/2), T_core));

fprintf('\n=== Fig 6: radial ===\n');
fprintf('  T(r<%d mm) = %.3f  (%d open, %d shadow)\n', ...
    round(U_HX/2), T_core, round(sum(Nr_op(core))), round(sum(Nr_sh(core))));

%% Slim runs (800 m and beyond) carry only the columns used above. Figs 7-10 need the
%% truth and strip columns, so they use imaging_open_sample.csv (a full-column sample of
%% the open run) put through the same gate, efficiency and smear.
if SLIM_OPEN
    open_ = read_run_csv(fullfile(RUN_DIR, 'imaging_open_sample.csv'));
    open_ = open_(open_.geo_theta_deg <= COLLIMATOR_GATE_DEG, :);
    open_ = open_(rand(height(open_),1) < HIT_EFF^2, :);
    exact_op_gtx = open_.geo_theta_x_deg;  exact_op_gty = open_.geo_theta_y_deg;
    [x0,y0,gtx,gty] = smearTrack(open_, RES_XY_MM, LAYER_GAP_MM);
    open_.ssd0_x_mm = x0;  open_.ssd0_y_mm = y0;
    open_.geo_theta_x_deg = gtx;  open_.geo_theta_y_deg = gty;  open_.geo_theta_deg = polarFromXY(gtx,gty);
    fprintf('Figs 7-10: slim run, using imaging_open_sample.csv (%d rows after gate/efficiency)\n', height(open_));
end

%% Figs 7-8: truth is the launch direction (mom0) if recorded, else the direction at layer 1
D2M = 1000*pi/180;
proj = @(th,ph) deal(atand(tand(th).*cosd(ph)), atand(tand(th).*sind(ph)));
if ismember('mom0_theta_deg', open_.Properties.VariableNames)
    TRUTH = 'mom0 (launch)';
    [tru_op_x, tru_op_y] = proj(open_.mom0_theta_deg, open_.mom0_phi_deg);
else
    TRUTH = '';
    warning('imaging_analysis:oldTruth', 'no mom0 column; Fig 8 truth is the layer-1 direction.');
    [tru_op_x, tru_op_y] = proj(open_.mom_theta_deg, open_.mom_phi_deg);
end

%% Fig 7: measured track angles (widths quoted as sigma_68, not rms)
figure(7); clf;
ang  = {open_.geo_theta_x_deg*D2M,  open_.geo_theta_y_deg*D2M,  open_.geo_theta_deg*D2M};
angs = {shadow.geo_theta_x_deg*D2M, shadow.geo_theta_y_deg*D2M, shadow.geo_theta_deg*D2M};
nm   = {'\theta_x (mrad)','\theta_y (mrad)','\theta (mrad)'};
for k = 1:3
    subplot(1,3,k);
    lim = prctile(abs(ang{k}), 99.5);
    e = linspace(min(0,-lim), lim, 60);  if k==3, e = linspace(0, lim, 60); end
    histogram(ang{k}, e, 'FaceColor', C_OP, 'EdgeColor','none', 'FaceAlpha',.75, 'DisplayName','open'); hold on;
    histogram(angs{k}, e, 'FaceColor', C_SH, 'EdgeColor','none', 'FaceAlpha',.55, 'DisplayName','shadow'); hold off;
    xlabel(nm{k});  ylabel('tracks');  grid on;  box on;
    if k < 3
        title(sprintf('\\sigma_{68} = %.2f mrad', (prctile(ang{k},84)-prctile(ang{k},16))/2), 'FontSize',10);
    else
        title(sprintf('median %.2f, 68%% < %.2f mrad', median(ang{k}), prctile(ang{k},68)), 'FontSize',10);
    end
    if k==1, legend('Location','northeast','FontSize',8); end
end
sgtitle('Fig 7 -- observed track angles', 'FontWeight','bold');

%% Fig 8: angular residual (measured - truth) = resolution
% A single Gaussian is fitted with a free mean: the field turns each proton by ~d/r_g over
% the standoff, a real offset of a few tenths of a mrad in x (~0 in y).
figure(8); clf;
res = { (exact_op_gtx - tru_op_x)*D2M, (open_.geo_theta_x_deg - tru_op_x)*D2M; ...
        (exact_op_gty - tru_op_y)*D2M, (open_.geo_theta_y_deg - tru_op_y)*D2M };
axn = {'x','y'};
s68 = @(v) (prctile(v,84) - prctile(v,16))/2;
for k = 1:2
    subplot(1,2,k);
    lim = prctile(abs(res{k,2}), 99.5);
    e = linspace(-lim, lim, 70);
    [hc, ee] = histcounts(res{k,2}, e);  bc = (ee(1:end-1)+ee(2:end))/2;
    histogram(res{k,2}, e, 'FaceColor', C_OP, 'EdgeColor','none', 'FaceAlpha',.8);  hold on;
    med   = median(res{k,2});
    s68v  = s68(res{k,2});
    oneGauss = @(p,x) p(1)*exp(-(x-p(2)).^2/(2*p(3)^2));
    p0 = [max(hc), med, s68v];
    lb = [0,        med-1.5, 0.1];
    ub = [2*max(hc), med+1.5, 25.0];
    pf = lsqcurvefit(oneGauss, double(p0), double(bc), double(hc), double(lb), double(ub), fopts);
    [mfit, sfit] = deal(pf(2), pf(3));
    xf = linspace(-lim, lim, 400);
    plot(xf, oneGauss(pf, xf), 'r--', 'LineWidth', 1.8, 'DisplayName', 'Gaussian fit');
    xline(mfit, 'r:', 'LineWidth', 1, 'HandleVisibility', 'off');
    legend('show', 'Location', 'northeast', 'FontSize', 8);
    fprintf('  %s: Gaussian fit  mu = %+.3f  sigma = %.3f mrad  (sigma_68 %.3f)\n', ...
            axn{k}, mfit, sfit, s68v);
    xline(0,'k:', 'HandleVisibility', 'off');  hold off;
    xlabel(sprintf('\\theta_%s obs - truth (mrad)', axn{k}));  ylabel('tracks');  grid on;  box on;
    title(sprintf('\\sigma = %.2f mrad (fit)   |   \\sigma_{68} = %.2f mrad   |   >5 mrad: %.1f%%', ...
                  sfit, s68v, 100*mean(abs(res{k,2})>5)), 'FontSize', 10);
end
sgtitle(sprintf('Fig 8 -- resolution (%s)', TRUTH), 'FontWeight','bold');

fprintf('\n=== Fig 8: residual (truth = %s) ===\n', TRUTH);
for k = 1:2
    fprintf('  %s: sigma_68 exact %.3f | +pixel %.3f mrad | pixel term %.3f (budget %.3f) | >5mrad %.1f%%\n', ...
        axn{k}, s68(res{k,1}), s68(res{k,2}), ...
        sqrt(max(0, s68(res{k,2})^2 - s68(res{k,1})^2)), SIG_POS_MRAD, 100*mean(abs(res{k,2})>5));
end

%% Fig 10: strip hodoscope, energy from dE/dx
% The two crossed layers of 1 cm plastic scintillator strips record the energy each layer
% absorbs. There is no hard energy threshold, so protons below 200 MeV (some of which stop
% inside the plastic) also appear, with much larger deposits.
if ismember('stripx_id', open_.Properties.VariableNames)
    nsx = max(open_.stripx_id) + 1;  nsy = max(open_.stripy_id) + 1;
    edep_total = open_.stripx_edep_MeV + open_.stripy_edep_MeV;

    % Calibration from the open run: bin by true kinetic energy at layer 1 (no material
    % between there and the strips), take the median deposit per bin (robust to the Landau
    % tail), and fit edep(KE) = a*KE^-b + c through the medians, weighted by sqrt(bin
    % count). The fit is smooth where the sparsely populated high-energy bins are not.
    nBins = 25;
    keEdges = linspace(prctile(open_.ssd1_ke_MeV, 0.5), prctile(open_.ssd1_ke_MeV, 99.5), nBins+1);
    keCentre = (keEdges(1:end-1) + keEdges(2:end)) / 2;
    edepMedian = nan(1, nBins);
    binCount   = zeros(1, nBins);
    for b = 1:nBins
        m = open_.ssd1_ke_MeV >= keEdges(b) & open_.ssd1_ke_MeV < keEdges(b+1);
        binCount(b) = sum(m);
        if any(m), edepMedian(b) = median(edep_total(m)); end
    end
    good = ~isnan(edepMedian) & binCount >= 5;
    calModel = @(p,x) p(1)*x.^(-p(2)) + p(3);
    wts  = sqrt(binCount(good));
    pcal = lsqcurvefit(@(p,x) wts.*calModel(p,x), [100, 1, 2], double(keCentre(good)), double(wts.*edepMedian(good)), ...
                        [0 0.1 0], [1e6 5 20], fopts);
    keFine   = linspace(min(keCentre(good)), max(keCentre(good)), 2000);
    edepFine = calModel(pcal, keFine);
    [edepFineSorted, ordf] = sort(edepFine);         % calModel decreases with KE;
    keFineSorted = keFine(ordf);                     % interp1 needs an increasing axis
    ke_reco = interp1(edepFineSorted, keFineSorted, edep_total, 'linear', 'extrap');
    resid_frac = (ke_reco - open_.ssd1_ke_MeV) ./ open_.ssd1_ke_MeV;

    figure(10); clf;
    subplot(1,2,1);
    scatter(open_.ssd1_ke_MeV, edep_total, 4, [0.7 0.7 0.7], 'filled', ...
        'MarkerFaceAlpha', 0.25); hold on;
    plot(keFine, edepFine, 'r-', 'LineWidth', 2);
    ylim([0 20])
    xlabel('truth KE (MeV, ssd1\_ke\_MeV)'); ylabel('stripx + stripy edep (MeV)');
    title('dE/dx calibration curve'); grid on; box on; hold off;
    legend('per-event', sprintf('fit: %.0f\\cdotKE^{-%.2f} + %.2f', pcal(1), pcal(2), pcal(3)), ...
        'Location','northeast', 'FontSize', 8);

    % Resolution for E >= 200 MeV only: below that the deposit-vs-energy relation turns
    % over as protons stop in the strips, which this calibration does not model.
    m200 = open_.ssd1_ke_MeV >= 200;
    subplot(1,2,2);
    lim = prctile(abs(resid_frac(m200)), 99);
    histogram(resid_frac(m200), linspace(-lim, lim, 60), 'FaceColor', C_OP, 'EdgeColor', 'none');
    xlabel('(E_{reco} - E_{truth}) / E_{truth}'); ylabel('tracks'); grid on; box on;
    s68resid = (prctile(resid_frac(m200),84) - prctile(resid_frac(m200),16))/2;
    title(sprintf('energy resolution (E \\geq 200 MeV): \\sigma_{68} = %.1f%%', 100*s68resid), 'FontSize', 10);

    sgtitle('Fig 10 -- strip hodoscope: energy from dE/dx', 'FontWeight','bold');

    fprintf('\n=== Fig 10: strip hodoscope ===\n');
    fprintf('  %d x-strips x %d y-strips, 1 cm pitch\n', nsx, nsy);
    fprintf('  calibration fit: edep = %.1f * KE^-%.3f + %.2f MeV\n', pcal(1), pcal(2), pcal(3));
    fprintf('  energy resolution (E >= 200 MeV, calibration from open run): sigma_68 = %.1f%% (n=%d)\n', ...
        100*s68resid, sum(m200));
    fprintf('  median edep: %.2f MeV at truth KE %.0f MeV (lowest-energy bin) -> %.2f MeV at %.0f MeV (highest-energy bin)\n', ...
        edepMedian(find(good,1)), keCentre(find(good,1)), edepMedian(find(good,1,'last')), keCentre(find(good,1,'last')));
end

%% Streaming mode: save the figure inputs (the fields load_run.m returns) to the run folder,
%% since the fig_*.m scripts cannot load the raw data at this size.
if STREAM
    D = struct();
    D.STANDOFF_M = STANDOFF_M;  D.RUN_DIR = RUN_DIR;  D.C_OP = C_OP;  D.C_SH = C_SH;
    D.U_HX = U_HX;  D.U_HY = U_HY;  D.sigma_src = sigma_src;  D.SIGMA_TOT_MRAD = SIGMA_TOT_MRAD;
    D.CELL_MM = CELL_MM;  D.xc = xc;  D.T_map = T;  D.N_op = N_op;  D.N_sh = N_sh;
    D.r_ctr = r_ctr;  D.Tr = Tr;  D.Tr_err = Tr_err;  D.T_core = T_core;
    D.dens_op = dens_op;  D.dens_sh = dens_sh;
    D.res_exact = {res{1,1}; res{2,1}};  D.res_smear = {res{1,2}; res{2,2}};  D.TRUTH = TRUTH;
    D.haveStrips = ismember('stripx_id', open_.Properties.VariableNames);  D.F10 = struct();
    if D.haveStrips
        D.F10.truthKE = double(open_.ssd1_ke_MeV);
        D.F10.edep_total = double(open_.stripx_edep_MeV + open_.stripy_edep_MeV);
    end
    D.n_sh = n_sh;  D.n_op = n_op;
    save(fullfile(RUN_DIR, 'figcache.mat'), 'D', '-v7.3');
    fprintf('saved figure cache %s\n', fullfile(RUN_DIR, 'figcache.mat'));
end

%% ---- local functions ----

% Distinct weight values without sorting a ~1e8-element vector: weights come in contiguous
% blocks (one per stratum), so the values at the block starts are all the distinct ones.
function u = weightValues(w)
    w = w(:);
    u = unique(w([true; w(2:end) ~= w(1:end-1)]))';
end

% histcounts / histcounts2 in 5e7-element chunks (bounded temporary memory)
function N = hist1chunk(v, e)
    N = zeros(1, numel(e)-1);  step = 5e7;
    for i = 1:step:numel(v)
        j = min(numel(v), i+step-1);
        N = N + histcounts(v(i:j), e);
    end
end
function N = hist2chunk(x, y, e)
    N = zeros(numel(e)-1);  step = 5e7;
    for i = 1:step:numel(x)
        j = min(numel(x), i+step-1);
        N = N + histcounts2(x(i:j), y(i:j), e, e);
    end
end

% Weighted histograms: each block of equal weight is binned and scaled.
function N = whist1(v, w, e)
    N = zeros(1, numel(e)-1);
    for u = weightValues(w)
        m = (w == u);
        N = N + double(u) * hist1chunk(v(m), e);
    end
end
function N = whist2(x, y, w, e)
    N = zeros(numel(e)-1);
    for u = weightValues(w)
        m = (w == u);
        N = N + double(u) * hist2chunk(x(m), y(m), e);
    end
end

function b = fileBytes(f)
    b = 0;
    if ~isempty(f), d = dir(f); if ~isempty(d), b = d.bytes; end, end
end

% Gaussian smear of the layer-0 and layer-1 hits; angles recomputed over the lever arm.
function [x0, y0, gtx, gty] = smearTrack(tbl, res, gap)
    N   = height(tbl);
    x0  = tbl.ssd0_x_mm + res*randn(N,1);
    y0  = tbl.ssd0_y_mm + res*randn(N,1);
    x1  = tbl.ssd1_x_mm + res*randn(N,1);
    y1  = tbl.ssd1_y_mm + res*randn(N,1);
    gtx = atand((x1 - x0) / gap);
    gty = atand((y1 - y0) / gap);
end

% Streamed version of the gate -> efficiency -> smear -> back-projection chain, for runs
% too large to load (1600 m: ~374M rows per run). Reads 2e7 rows at a time and keeps only
% each surviving proton's back-projected (x, y) in single precision; also returns the
% first P.nKeep processed rows as a small table (smeared ssd0 + angles, exact ssd0) for
% the diagnostic figures. Same physics as the in-memory path; only the order of the
% random draws differs.
function [X, Y, nIn, nGate, sub] = streamBackproject(fname, P)
    fid = fopen(fname, 'r');
    if fid < 0, error('streamBackproject:noFile', 'cannot open %s', fname); end
    names = strsplit(strtrim(fgetl(fid)), ',');
    need  = {'ssd0_x_mm','ssd0_y_mm','ssd1_x_mm','ssd1_y_mm','ssd1_ke_MeV','geo_theta_deg'};
    ix = zeros(1, numel(need));
    for k = 1:numel(need)
        c = find(strcmp(names, need{k}), 1);
        if isempty(c), fclose(fid); error('streamBackproject:noCol', '%s has no %s column', fname, need{k}); end
        ix(k) = c;
    end
    fmt = repmat('%f32', 1, numel(names));
    Xc = {};  Yc = {};  nIn = 0;  nGate = 0;  sub = table();
    while true
        C = textscan(fid, fmt, 2e7, 'Delimiter', ',', 'CollectOutput', true, 'EmptyValue', NaN);
        M = C{1};  clear C;
        if isempty(M), break; end
        nIn = nIn + size(M, 1);
        M = double(M(M(:, ix(6)) <= P.gate, :));
        nGate = nGate + size(M, 1);
        M = M(rand(size(M,1), 1) < P.eff^2, :);
        n = size(M, 1);
        x0 = M(:,ix(1)) + P.res*randn(n,1);  y0 = M(:,ix(2)) + P.res*randn(n,1);
        x1 = M(:,ix(3)) + P.res*randn(n,1);  y1 = M(:,ix(4)) + P.res*randn(n,1);
        gtx = atand((x1 - x0) / P.gap);  gty = atand((y1 - y0) / P.gap);
        ke  = M(:, ix(5));  p = sqrt(ke .* (ke + 2*P.mp));
        dx  = -(P.d_m^2 ./ (2 * p / (299.8 * P.B_T))) * 1e3;
        Xc{end+1} = single(x0 - tand(gtx)*P.proj + dx);   %#ok<AGROW>
        Yc{end+1} = single(y0 - tand(gty)*P.proj);        %#ok<AGROW>
        if height(sub) < P.nKeep
            k = min(n, P.nKeep - height(sub));
            sub = [sub; table(x0(1:k), y0(1:k), gtx(1:k), gty(1:k), ...
                   atand(hypot(tand(gtx(1:k)), tand(gty(1:k)))), M(1:k,ix(1)), M(1:k,ix(2)), ...
                   'VariableNames', {'ssd0_x_mm','ssd0_y_mm','geo_theta_x_deg','geo_theta_y_deg', ...
                                     'geo_theta_deg','exact_x0','exact_y0'})];   %#ok<AGROW>
        end
        fprintf('    %s: %d rows read\n', fname, nIn);
    end
    fclose(fid);
    X = vertcat(Xc{:});  Y = vertcat(Yc{:});
end
