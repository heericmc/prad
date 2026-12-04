function D = load_run(STANDOFF_M, TARGET)
%LOAD_RUN  Load one shadow + open-field run pair and reduce it to the quantities the fig_*.m
% scripts plot: back-projected count maps, the radial transmission profile, angular
% residuals and strip-hodoscope energy inputs.
%
%   D = load_run(100)                   bare uranium slab at 100 m
%   D = load_run(100, '_Al')            aluminum slab
%   D = load_run(100, '_satellite')     whole satellite with the uranium plate
%   D = load_run(100, '_satelliteNoU')  whole satellite without the plate
%
% The run is read from run_dir(STANDOFF_M, ['_counted' TARGET]). The reconstruction is
% the same as imaging_analysis.m's:
%   1. collimator gate on the measured track angle,
%   2. 99% hit efficiency per Si layer,
%   3. 30 um binary-pixel smear of each hit, track angle recomputed from the smeared hits,
%   4. back-projection to the target plane with a per-track magnetic bending correction.
%
% Runs too large to load here (1600 m) are first processed by imaging_analysis.m in
% streaming mode, which writes figcache.mat into the run folder with the same fields.
if nargin < 2, TARGET = ''; end
RUN_DIR = run_dir(STANDOFF_M, ['_counted' TARGET]);

%% fixed design constants
SIG_MCS_MRAD = 1.305;          % flux-weighted multiple-scattering angle per track (Highland)
COLLIMATOR_DESIGN_DEG = 11.7;  % on-axis acceptance half-angle of the tube collimator
BIN_MM = 20;  U_HX = 200;  U_HY = 200;     % map bin, slab half-widths (mm)
C_OP = [0.161 0.471 0.839];  C_SH = [0.922 0.408 0.204];

cacheFile = fullfile(RUN_DIR, 'figcache.mat');
if isfile(cacheFile) && isempty(TARGET)
    shf = find_csv(RUN_DIR, 'imaging_shadow');
    if isempty(shf) || dir(shf).bytes > 6e9
        S = load(cacheFile, 'D');  D = S.D;
        fprintf('load_run: %s (figure cache from imaging_analysis.m streaming mode)\n', cacheFile);
        return;
    end
end
if isempty(find_csv(RUN_DIR, 'imaging_shadow'))
    error('load_run:noData', 'No imaging_shadow.csv in %s', RUN_DIR);
end

Z_SSD0 =  STANDOFF_M/2 * 1e3;  Z_URAN = -Z_SSD0;  PROJ = Z_SSD0 - Z_URAN;
SIG_POS_MRAD   = 0.612 / 5;                        % pixel term, 100 mm lever arm
SIG_CHROM_MRAD = 0.297 * (STANDOFF_M/1000);        % residual chromatic bending blur
SIGMA_TOT_MRAD = sqrt(SIG_MCS_MRAD^2 + SIG_POS_MRAD^2 + SIG_CHROM_MRAD^2);
sigma_src      = SIGMA_TOT_MRAD*1e-3 * PROJ;       % PSF sigma at the target plane (mm)
CELL_MM        = max(U_HX, round(1.75*sigma_src));

%% load
shadow = read_run_csv(find_csv(RUN_DIR, 'imaging_shadow'));
open_  = read_run_csv(find_csv(RUN_DIR, 'imaging_open'));
SLIM_OPEN = ~ismember('mom0_theta_deg', open_.Properties.VariableNames) && isfile(fullfile(RUN_DIR, 'imaging_open_sample.csv'));
stSh   = read_run_stats(fullfile(RUN_DIR, 'imaging_shadow_stats.csv'));
stOp   = read_run_stats(fullfile(RUN_DIR, 'imaging_open_stats.csv'));
n_sh   = stSh.n_fired;  n_op = stOp.n_fired;

% The shadow measurement is two independent runs: protons that miss the target
% (imaging_shadow.csv) and protons aimed at it (imaging_shadow_uranium.csv, or
% imaging_shadow_blockhit.csv for the aluminum and satellite targets). Each shadow row is
% weighted by (open-run real time) / (its own run's real time), so all shadow counts below
% are in open-run units.
t_op = stOp.t_real;
shadow.w = repmat(t_op / stSh.t_real, height(shadow), 1);
uBase = 'imaging_shadow_uranium';
if ~isfile(fullfile(RUN_DIR, [uBase '.csv'])), uBase = 'imaging_shadow_blockhit'; end
uFile = fullfile(RUN_DIR, [uBase '.csv']);
if isfile(uFile)
    stU = read_run_stats(fullfile(RUN_DIR, [uBase '_stats.csv']));
    su  = read_run_csv(uFile);
    su  = su(:, ismember(su.Properties.VariableNames, shadow.Properties.VariableNames));
    su.w = repmat(t_op / stU.t_real, height(su), 1);
    shadow = [shadow; su(:, shadow.Properties.VariableNames)];
elseif ~any(strcmp(stSh.sampling, {'split', 'all'}))
    warning('load_run:noTargetStratum', '%s: no target-hit run found, scatter-in is missing.', RUN_DIR);
end
SRC_HX_MM = stOp.src_hx_mm;

% The target is far too small to change the global trigger rate, only the rate inside its
% own shadow, so the weighted shadow/open trigger ratio should be close to 1. A large
% deviation points to missing or corrupted rows rather than a real shadow.
eff_ratio = sum(shadow.w) / height(open_);
if abs(eff_ratio - 1) > 0.10
    warning('load_run:globalEffGap', ...
        ['%s: shadow/open global trigger ratio = %.3f, more than 10%% from 1. Check the ' ...
         'run for missing rows before trusting its transmission values.'], RUN_DIR, eff_ratio);
end

% Collimator gate: keep tracks whose measured angle is inside the design acceptance plus
% 3 sigma of the tracker's own multiple scattering, so tracks that were truly inside the
% acceptance are not cut by measurement noise.
SIG_MCS_DEG = SIG_MCS_MRAD * 1e-3 * (180/pi);
COLLIMATOR_GATE_DEG = COLLIMATOR_DESIGN_DEG + 3 * SIG_MCS_DEG;
shadow = shadow(shadow.geo_theta_deg <= COLLIMATOR_GATE_DEG, :);
open_  = open_ (open_.geo_theta_deg  <= COLLIMATOR_GATE_DEG, :);

%% detector response: 99% efficiency per layer (2 layers), 30 um binary pixel
PIXEL_PITCH_UM = 30;  RES_XY_MM = PIXEL_PITCH_UM/sqrt(12)/1e3;
HIT_EFF = 0.99;  LAYER_GAP_MM = 100;
% Each random step has its own seed and smearTrack draws row by row, so a given row gets
% the same efficiency/smear draws regardless of what follows it. Runs that share files
% (e.g. the satellite runs with and without the plate share the open run and the
% target-missing stratum) therefore treat those rows identically, which
% fig_ratio_satU_vs_satNoU.m relies on for its correlated errors.
rng(1);
shadow = shadow(rand(height(shadow),1) < HIT_EFF^2, :);
rng(2);
open_  = open_ (rand(height(open_ ),1) < HIT_EFF^2, :);

if ~SLIM_OPEN, exact_op_gtx = open_.geo_theta_x_deg;  exact_op_gty = open_.geo_theta_y_deg; end

polarFromXY = @(gtx,gty) atand(hypot(tand(gtx), tand(gty)));
rng(3);
[x0,y0,gtx,gty] = smearTrack(shadow, RES_XY_MM, LAYER_GAP_MM);
shadow.ssd0_x_mm = x0;  shadow.ssd0_y_mm = y0;
shadow.geo_theta_x_deg = gtx;  shadow.geo_theta_y_deg = gty;  shadow.geo_theta_deg = polarFromXY(gtx,gty);
rng(4);
[x0,y0,gtx,gty] = smearTrack(open_, RES_XY_MM, LAYER_GAP_MM);
open_.ssd0_x_mm = x0;  open_.ssd0_y_mm = y0;
open_.geo_theta_x_deg = gtx;  open_.geo_theta_y_deg = gty;  open_.geo_theta_deg = polarFromXY(gtx,gty);

%% back-projection to the target plane
% The 0.1 G field (+y) bends each proton toward -x by d^2/(2 r_g) over the standoff d;
% projecting the measured (already bent) direction back overshoots by that amount.
B_T = 0.1e-4;  mp = 938.272;  d_m = PROJ / 1e3;
p_sh = sqrt(shadow.ssd1_ke_MeV .* (shadow.ssd1_ke_MeV + 2*mp));
p_op = sqrt(open_.ssd1_ke_MeV  .* (open_.ssd1_ke_MeV  + 2*mp));
dx_sh = -(d_m^2 ./ (2 * p_sh / (299.8 * B_T))) * 1e3;
dx_op = -(d_m^2 ./ (2 * p_op / (299.8 * B_T))) * 1e3;
sh.x  = shadow.ssd0_x_mm - tand(shadow.geo_theta_x_deg)*PROJ + dx_sh;
sh.y  = shadow.ssd0_y_mm - tand(shadow.geo_theta_y_deg)*PROJ;
sh.w  = shadow.w;
op.x  = open_.ssd0_x_mm - tand(open_.geo_theta_x_deg)*PROJ + dx_op;
op.y  = open_.ssd0_y_mm - tand(open_.geo_theta_y_deg)*PROJ;

%% 2D count maps at the target plane
max_bend_mm = (d_m^2 / (2 * 214937)) * 1e3;       % 214937 mm = r_g of a 200 MeV proton in 0.1 G
edges_lim = ceil((SRC_HX_MM + max_bend_mm + 3*sigma_src) / BIN_MM + 1) * BIN_MM;
edges = (-edges_lim - BIN_MM/2) : BIN_MM : (edges_lim + BIN_MM/2);
xc = (edges(1:end-1) + edges(2:end)) / 2;
N_sh = whist2(sh.x, sh.y, sh.w, edges)';
V_sh = whist2(sh.x, sh.y, sh.w.^2, edges)';       % variance of the weighted shadow counts
N_op = histcounts2(op.x, op.y, edges, edges)';
T_map = N_sh ./ max(N_op, 0.5);

%% radial transmission about the shadow centre
r_sh = hypot(sh.x, sh.y);  r_op = hypot(op.x, op.y);
r_edges = 0 : BIN_MM : ceil((U_HX*sqrt(2) + 3*sigma_src)/BIN_MM)*BIN_MM;
r_ctr   = (r_edges(1:end-1)+r_edges(2:end))/2;
Nr_sh = whist1(r_sh, sh.w, r_edges);
Vr_sh = whist1(r_sh, sh.w.^2, r_edges);
Nr_op = histcounts(r_op, r_edges);
Tr     = Nr_sh ./ max(Nr_op, 1);
Tr_err = sqrt(Vr_sh ./ max(Nr_op,1).^2 + Tr.^2 ./ max(Nr_op,1));
core   = r_ctr < U_HX/2;
T_core = sum(Nr_sh(core)) / max(sum(Nr_op(core)), 1);
% raw radial counts per shadow stratum (one row per distinct weight), for propagating
% errors between runs that share a stratum
w_strata  = unique(sh.w(:))';
Nr_strata = zeros(numel(w_strata), numel(r_ctr));
for k = 1:numel(w_strata), Nr_strata(k,:) = histcounts(r_sh(sh.w == w_strata(k)), r_edges); end
area_cm2 = pi * (r_edges(2:end).^2 - r_edges(1:end-1).^2) / 100;
dens_op = Nr_op ./ area_cm2;  dens_sh = Nr_sh ./ area_cm2;

%% Slim runs (800 m and beyond) carry only the columns used above. The resolution and
%% energy figures need the truth and strip columns, so they use imaging_open_sample.csv
%% (a full-column sample of the open run) put through the same gate, efficiency and smear.
if SLIM_OPEN
    open_ = read_run_csv(fullfile(RUN_DIR, 'imaging_open_sample.csv'));
    open_ = open_(open_.geo_theta_deg <= COLLIMATOR_GATE_DEG, :);
    open_ = open_(rand(height(open_),1) < HIT_EFF^2, :);
    exact_op_gtx = open_.geo_theta_x_deg;  exact_op_gty = open_.geo_theta_y_deg;
    [x0,y0,gtx,gty] = smearTrack(open_, RES_XY_MM, LAYER_GAP_MM);
    open_.ssd0_x_mm = x0;  open_.ssd0_y_mm = y0;
    open_.geo_theta_x_deg = gtx;  open_.geo_theta_y_deg = gty;  open_.geo_theta_deg = polarFromXY(gtx,gty);
end

%% angular residuals, measured - true launch direction (fitted in fig8_angular_resolution.m)
D2M = 1000*pi/180;
proj = @(th,ph) deal(atand(tand(th).*cosd(ph)), atand(tand(th).*sind(ph)));
if ismember('mom0_theta_deg', open_.Properties.VariableNames)
    TRUTH = 'mom0 (launch)';
    [tru_op_x, tru_op_y] = proj(open_.mom0_theta_deg, open_.mom0_phi_deg);
else
    TRUTH = '';
    [tru_op_x, tru_op_y] = proj(open_.mom_theta_deg, open_.mom_phi_deg);
end
res_exact = { (exact_op_gtx - tru_op_x)*D2M ; (exact_op_gty - tru_op_y)*D2M };
res_smear = { (open_.geo_theta_x_deg - tru_op_x)*D2M ; (open_.geo_theta_y_deg - tru_op_y)*D2M };

%% strip-hodoscope energy inputs (calibrated in fig10_energy_resolution.m)
haveStrips = ismember('stripx_id', open_.Properties.VariableNames);
F10 = struct();
if haveStrips
    F10.truthKE    = open_.ssd1_ke_MeV;
    F10.edep_total = open_.stripx_edep_MeV + open_.stripy_edep_MeV;
end

%% pack
D = struct();
D.STANDOFF_M = STANDOFF_M;  D.RUN_DIR = RUN_DIR;
D.C_OP = C_OP;  D.C_SH = C_SH;
D.U_HX = U_HX;  D.U_HY = U_HY;  D.sigma_src = sigma_src;  D.SIGMA_TOT_MRAD = SIGMA_TOT_MRAD;
D.CELL_MM = CELL_MM;
D.xc = xc;  D.T_map = T_map;  D.N_op = N_op;  D.N_sh = N_sh;  D.V_sh = V_sh;  D.BIN_MM = BIN_MM;
D.r_ctr = r_ctr;  D.Tr = Tr;  D.Tr_err = Tr_err;  D.T_core = T_core;
D.dens_op = dens_op;  D.dens_sh = dens_sh;
D.Nr_sh = Nr_sh;  D.Nr_op = Nr_op;  D.w_strata = w_strata;  D.Nr_strata = Nr_strata;
D.res_exact = res_exact;  D.res_smear = res_smear;  D.TRUTH = TRUTH;
D.haveStrips = haveStrips;  D.F10 = F10;
D.n_sh = n_sh;  D.n_op = n_op;
end

%% ---- local functions ----
function [x0, y0, gtx, gty] = smearTrack(tbl, res, gap)
    % Gaussian smear of the layer-0 and layer-1 hits; angles recomputed over the lever arm.
    % randn(4,N)' draws row by row, so row i always gets the same four numbers.
    N   = height(tbl);
    e   = res * randn(4, N)';
    x0  = tbl.ssd0_x_mm + e(:,1);
    y0  = tbl.ssd0_y_mm + e(:,2);
    x1  = tbl.ssd1_x_mm + e(:,3);
    y1  = tbl.ssd1_y_mm + e(:,4);
    gtx = atand((x1 - x0) / gap);
    gty = atand((y1 - y0) / gap);
end

% Weighted histograms. The weights take only a few distinct values (one per stratum), so
% each group is binned with histcounts and scaled.
function N = whist1(v, w, e)
    N = zeros(1, numel(e)-1);
    for u = unique(w(:))'
        m = (w == u);
        N = N + u * histcounts(v(m), e);
    end
end
function N = whist2(x, y, w, e)
    N = zeros(numel(e)-1);
    for u = unique(w(:))'
        m = (w == u);
        N = N + u * histcounts2(x(m), y(m), e, e);
    end
end
