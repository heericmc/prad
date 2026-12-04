# prad

Author: heericmc  

## Build

Needs Geant4 11.2.2 (built with UI/Vis drivers, or pass `-DWITH_GEANT4_UIVIS=OFF` for a
batch-only build), CMake >= 3.16, a C++20 compiler (built and tested with GCC 12.2.0).

```bash
cmake -S . -B build -DGeant4_DIR=/path/to/geant4/lib64/cmake/Geant4
cmake --build build -j
```

The build copies `mac_files/*.mac` and the physics input files
(`diff_flux_AP9_i316.csv`, `run1.AP9.output_mean_flux.txt`) into `build/` automatically.
Executable: `build/MAIN`.

## Standoff and target geometry (compile-time, rebuild required)

- `src/DetectorConstruction.cc`, `ImagingDet::kStandoff`: set to the standoff you want,
  then rebuild. Everything else (world size, source-plane geometry, alignment bending)
  derives from this one value automatically. The startup log prints
  `[Det] Standoff = <N> m` -- confirm it reads the value you set.
- `MAIN.cc`'s `mtRunManager->SetNumberOfThreads(32)`: set to your allocated core count
  before building.
- `SatelliteModel::kUseSatellite` (in `DetectorConstruction.cc`): `true` builds the
  whole-satellite target (`geometry/satellite_U.gdml`, hand-translated into native Geant4
  solids since this build has no GDML support); `false` builds the bare uranium slab.
  `SatelliteModel::kIncludePlate` controls whether the satellite's embedded uranium plate
  is present.

## Running

Two run macros, reused across every standoff build:

- `mac_files/imaging_open.mac` -- open-field reference (no target)
- `mac_files/imaging_shadow.mac` -- shadow run (target present)
- `mac_files/imaging_satellite_shadow.mac` -- satellite-target shadow run (requires
  `SatelliteModel::kUseSatellite = true`)

```bash
cd build
SEED=<unique> SAMPLING=direct  ./MAIN imaging_open.mac     # open-field reference
SEED=<unique> SAMPLING=direct  ./MAIN imaging_shadow.mac   # shadow, direct part
SEED=<unique> SAMPLING=uranium ./MAIN imaging_shadow.mac   # shadow, target-scatter part
```

`SAMPLING` (env var) selects the source-sampling scheme:

| `SAMPLING=` | fires |
|---|---|
| `direct` | candidates that do not hit the target and whose bent path reaches the collimator+tracker envelope |
| `uranium` | candidates that hit the target, at their true angle |
| `all` | every candidate (brute force; used for the satellite runs) |

A shadow measurement is two independent jobs (`direct` + `uranium`), each with its own
real-time equivalent (`t_real = n_ref / (J_3D(90deg) * pi*sin^2(ref_cone_deg) * (2*src_hx_mm/10)^2)`,
`J_3D(90deg) = 160.09`); weight each by (its own real time) / (the open run's real time)
when combining. Satellite runs use `SAMPLING=all` in a single job (no direct/uranium
split).

Each run writes `imaging_{shadow,open}.csv` + `imaging_{shadow,open}_stats.csv` (satellite
runs: `imaging_shadow_satellite.csv` / `..._stats.csv`) to the working directory.
`*_stats.csv` columns: `n_fired,n_cand,n_ref,ref_cone_deg,src_hx_mm,sampling,seed`.

**Merging chunks:** concatenate CSV rows (keep one header); in the stats file, sum
`n_fired`/`n_cand`/`n_ref` column-by-column (`ref_cone_deg`, `src_hx_mm`, `sampling` must
match across every chunk being merged). Before merging, confirm every chunk used a
distinct `SEED` and that no two chunk CSVs are byte-identical (md5).

## Output CSV columns

`ssd0/1/2_{x,y}_mm`, `_edep_keV`, `_time_ns` (tracker layers 0-2; layer 2 columns are
empty in this 2-layer build); `stripx_id`/`stripy_id` + `_edep_MeV` (X-Y strip hodoscope
trigger stage); `geo_theta{_x,_y}_deg`/`geo_phi_deg` (reconstructed track angle from
layers 0-1); `mom_theta_deg`/`mom_phi_deg` (true momentum direction at the tracker);
`mom0_theta_deg`/`mom0_phi_deg` (true momentum direction at birth); `src_{x,y,z}_mm`
(birth position); `birth_ke_MeV`, `birth_pitch_deg`, `birth_gyro_deg` (birth energy and
direction).

## Published datasets

| configuration | standoff | open n_fired | shadow n_fired (direct / target-scatter) | `src_hx_mm` |
|---|---|---|---|---|
| bare uranium slab | 100 m | 100,800,000 | 800,000 / 200,000,000 | 612.72 |
| bare uranium slab | 200 m | 1,000,000 | 1,000,000 / 70,000,000 | 1226.21 |
| bare uranium slab | 400 m | 13,000,000 | 13,000,000 / 370,000,000 | 2458.65 |
| bare uranium slab | 800 m | 210,000,000 | 210,000,000 / 2,000,000,000 | 4966.82 |
| bare uranium slab | 1600 m | 1,000,000,000 | 1,000,000,000 / 3,000,000,000 | 10320.29 |
| satellite, no uranium plate | 10 m | -- | 16,000,000,000 (`SAMPLING=all`) | 1636.03 |

All bare-slab runs use the Al tube-taper collimator (`CollTube`, 11.7 deg design angle)
and the counted-sampling scheme above. The satellite run uses the same tracker/collimator
geometry with `SatelliteModel::kUseSatellite = true`.

## Geometry notes

- 2 Si tracking layers, 100 mm apart (`Det::` namespace in `DetectorConstruction.cc`),
  chosen so the pixel-resolution term is subdominant to multiple Coulomb scattering.
- Al tube-taper collimator (`CollTube::kDesignDeg = 11.7` deg): a single square bore
  wrapping the tracker's whole active area, wall thickness mass-optimized into a 20-zone
  taper (see `CollTube` and the zone-table loop in `Construct()` for the full derivation
  and the stopping-power/track-confusion math behind the design angle and wall
  thickness).
- X-Y strip hodoscope trigger stage (1 cm plastic scintillator strips) gives a coarse
  (1 cm^2) hit position plus a dE/dx energy proxy, replacing a poly range filter + single
  scintillator slab.
- Satellite target (`geometry/satellite_U.gdml`, hand-translated in
  `DetectorConstruction.cc`'s `BuildSatellite()`): bus, electronics, battery, hydrazine
  tank, reaction wheels, optics, antenna feed, solar arrays, MLI blanket, and (optionally)
  an embedded uranium plate. The GDML's radiator is intentionally omitted -- its position
  geometrically overlaps the solar array (the GDML's own comment flags it as "sticking
  out").

## Analysis (MATLAB)

`analysis/` holds the MATLAB scripts that turn the simulation output into transmission
images, detection times and the paper figures. Tested with MATLAB R2026a; needs the
Optimization Toolbox (`lsqcurvefit`).

**Data location.** Each run is read from a folder
`run_<N>m_2layer10cm_v3_collTubeTaper_11p7deg<suffix>` (see `run_dir.m`) under the
directory named by the `PRAD_DATA_ROOT` environment variable, or under `data/` at the top
of this repository if it is not set. A run folder holds the merged CSV and stats files
of one configuration: `imaging_open.csv`, `imaging_shadow.csv` (`SAMPLING=direct`) and
`imaging_shadow_uranium.csv` (`SAMPLING=uranium`), each with its `_stats.csv`. For the
bare slab the suffix is `_counted`; for the other targets it is `_counted_Al`,
`_counted_satellite` or `_counted_satelliteNoU`.

```matlab
setenv('PRAD_DATA_ROOT', '/path/to/runs');
cd analysis
imaging_analysis          % full analysis + detection budget for one run (edit STANDOFF_M)
fig1_transmission_map     % publication figures, written to analysis/output/
```

**Reconstruction** (`imaging_analysis.m`, `load_run.m`). Each track is kept if its
measured angle is inside the collimator acceptance (11.7 deg plus 3 sigma of the
tracker's multiple scattering); a 99% hit efficiency per layer and a 30 um binary-pixel
smear are applied; the track is projected back from layer 0 to the target plane with a
per-track correction for bending in the 0.1 G field. Shadow rows are weighted by
(open-run real time) / (their own run's real time), so the transmission is
`T = N_shadow / N_open` in any region. The time to a 5-sigma detection is computed in a
cell of half-width `max(200 mm, 1.75 sigma_src)` about the shadow centre.

| script | output |
|---|---|
| `imaging_analysis.m` | detection budget (T, t_5sigma) and diagnostic figures for one run |
| `fig1_transmission_map.m` | transmission map + radial density + radial T(r) |
| `fig6_radial_transmission.m` | radial density and T(r) |
| `fig8_angular_resolution.m` | tracker angular resolution |
| `fig10_energy_resolution.m` | strip-hodoscope energy calibration and resolution |
| `fig_analytical_detection_time.m` | analytical t_5sigma vs standoff with the Geant4 points |
| `fig_flyby_velocity.m` | closest approach for 5 sigma in one flyby vs relative velocity |
| `fig_proton_source.m` | AP9 pitch-angle distribution and energy spectrum |
| `fig_satellite_composite.m` | satellite with and without uranium at 100 m |
| `fig_ratio_satU_vs_satNoU.m` | transmission ratio, satellite with / without uranium |
| `fig_satelliteNoU_100m.m`, `fig_satelliteNoU_10m.m` | satellite without uranium at 100 m and 10 m |
| `fig_solar_panels_10m.m` | visibility of the solar panels at 10 m |

`load_run.m`, `run_dir.m`, `find_csv.m`, `read_run_csv.m` and `read_run_stats.m` load the
data; `pub_*.m`, `case_lines.m` and `text_xticklabels.m` set the figure style.

Runs larger than 6 GB (1600 m) are streamed by `imaging_analysis.m`, which then saves the
reduced figure inputs to `figcache.mat` in the run folder for `load_run.m`.
`fig10_energy_resolution.m` with `EDEP = 'all'` or `'vis'` reads the additional columns
`stripx/stripy_edep_all_MeV` and `stripx/stripy_vis_MeV`; `EDEP = 'primary'` uses the
standard output.
