function S = read_run_stats(fname)
%READ_RUN_STATS  Read a run's *_stats.csv and convert it to an equivalent real exposure time.
% Columns: n_fired, n_cand, n_ref, ref_cone_deg, src_hx_mm, sampling, seed (see README.md).
% n_ref counts the candidate protons whose direction fell inside the reference cone of
% half-angle ref_cone_deg about the boresight. Since the candidate stream is the physical
% AP9 flux, that count fixes how much real time the run represents:
%   t_real = n_ref / (J_3D(90) * pi*sin^2(ref_cone) * A_src),   A_src = (2*src_hx)^2 cm^2
% where pi*sin^2(ref_cone) is the cosine-weighted solid angle of the cone and
% J_3D(90) = 160.09 cm^-2 s^-1 sr^-1 is the orbit-averaged E >= 200 MeV flux.
J_3D_90 = 160.09;
T = readtable(fname, 'TextType', 'string');
haveRef = ismember('n_ref', T.Properties.VariableNames) && T.n_ref(1) > 0;
if ~haveRef || (ismember('sampling', T.Properties.VariableNames) && T.sampling(1) == "legacy")
    error('read_run_stats:noRef', ['%s is not from a counted run; this analysis needs runs ' ...
          'made with one of the SAMPLING=direct|uranium|split|all source modes.'], fname);
end
S.n_fired   = T.n_fired(1);
S.n_ref     = T.n_ref(1);
S.src_hx_mm = T.src_hx_mm(1);
S.sampling  = char(T.sampling(1));
A_cm2       = (2*S.src_hx_mm/10)^2;
S.t_real    = S.n_ref / (J_3D_90 * pi*sind(T.ref_cone_deg(1))^2 * A_cm2);
end
