# prad

Author: heericmc  
License: [MIT](LICENSE)  

Geant4 Monte Carlo for a passive, standoff nuclear-material detection sensor concept: an
orbital arms-control / treaty-verification imaging system that looks for the shadow a
shielded object casts in the ambient Van Allen belt (AP9) trapped-proton flux. This is
**not** a weapon-design, implosion, or hydrodynamic-test simulation -- no explosive,
detonation, criticality, or weapon-internals physics appears anywhere in this codebase.
The manuscript is at [PAPER LINK PLACEHOLDER].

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
