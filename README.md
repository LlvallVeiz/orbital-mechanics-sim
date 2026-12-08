# orbital-mechanics-sim

A two-body orbital mechanics simulator in Go (standard library only):
Keplerian element ↔ state-vector conversion, analytic Kepler
propagation side by side with RK4 numerical integration, Hohmann and
bi-elliptic transfer planning, validation against hand-computed
reference values, and batch summaries of orbit lists.

Units are kilometres, seconds, and km/s throughout; angles on the
command line and in batch files are degrees, radians inside the
library.

## Background

A spacecraft under the gravity of one spherical body obeys
`r'' = -μr/r³`. Its trajectory is a Keplerian ellipse described either
by six classical elements `(a, e, i, Ω, ω, ν)` or by a Cartesian state
vector `(r, v)`; the two descriptions are exactly equivalent. Time
propagation needs Kepler's equation `M = E - e·sin E`, solved here by
Newton iteration, while the numerical path integrates the equations
of motion with fixed-step RK4 so the two can be compared — including
RK4's slow energy drift, which is reported rather than hidden.
Transfers between circular orbits use the vis-viva equation: the
two-impulse Hohmann transfer, and the three-impulse bi-elliptic
transfer that only wins for radius ratios above ≈ 11.94.

The full theory, constants, and checked sources are in
[docs/RESEARCH.md](docs/RESEARCH.md); every reference number used by
the tests is derived by hand in [docs/VALIDATION.md](docs/VALIDATION.md).

## Project structure

```
cmd/orbital-mechanics-sim/   CLI: elements, state, propagate, hohmann, validate, batch
internal/vec/                3D vectors (add, dot, cross, unit, angle)
internal/kepler/             Kepler's equation solver + anomaly conversions
internal/orbit/              elements/state types, constants, conversions, derived quantities
internal/propagate/          analytic Kepler propagation + RK4 integrator + comparison
internal/transfer/           Hohmann and bi-elliptic transfers
internal/batch/              CSV/JSON orbit lists -> summary rows
internal/report/             plain-text formatting for CLI output
docs/                        RESEARCH.md (theory + references), VALIDATION.md (hand calculations)
examples/                    input scenarios + output/ with real run outputs
```

## Build and run

Requires Go 1.22 or newer; no external dependencies.

```sh
go build -o orbital-mechanics-sim ./cmd/orbital-mechanics-sim
go test ./...
go vet ./...
```

Or with the Makefile: `make build`, `make test`, `make examples`.

## Examples

All outputs below are real program output, saved under
`examples/output/`.

### Elements → state vector (LEO, 400 km)

```sh
orbital-mechanics-sim elements -a 6778.137 -e 0.001 -i 51.6 -raan 40 -argp 90 -nu 0
```

```
elements:
  a_km        = 6778.137
  e           = 0.001000
  i_deg       = 51.600000
  raan_deg    = 40.000000
  argp_deg    = 90.000000
  nu_deg      = 0.000000
state:
  r_km        = (-2703.574024, 3221.994056, 5306.669638)
  v_km_s      = (-5.880334, -4.934186, 0.000000)
  |r|_km      = 6771.359
  |v|_km_s    = 7.676231
derived:
  period_s    = 5553.6243
  period_min  = 92.5604
  periapsis_km = 6771.359 (alt 393.222 km)
  apoapsis_km  = 6784.915 (alt 406.778 km)
  energy_km2_s2 = -29.403392
  angmom_km2_s  = 51978.5119
```

### Analytic vs RK4 propagation (eccentric orbit, quarter period)

```sh
orbital-mechanics-sim propagate -a 10000 -e 0.2 -i 30 -raan 80 -argp 45 -nu 0 -dt 2488 -method both -step 5
```

```
dt_s = 2488.000
analytic:
  r_km        = (-5078.860519, -8840.109995, 2001.461048)
  v_km_s      = (3.704824, -4.099465, -2.517480)
  |r|_km      = 10389.813
  |v|_km_s    = 6.071988
rk4:
  r_km        = (-5078.860519, -8840.109995, 2001.461048)
  v_km_s      = (3.704824, -4.099465, -2.517480)
  |r|_km      = 10389.813
  |v|_km_s    = 6.071988
rk4_steps = 498
position_diff_km = 0.000000111
velocity_diff_km_s = 0.000000000085
energy_drift_km2_s2 = -0.000000000046
angmom_drift_km2_s = -0.000000002
```

With 5 s steps the RK4 position agrees with the analytic solution to
1.11×10⁻⁷ km (0.11 mm) after 2488 s; the energy drift is
-4.6×10⁻¹¹ km²/s².

### Hohmann transfer LEO 300 km → GEO, with bi-elliptic comparison

```sh
orbital-mechanics-sim hohmann -r1-alt 300 -r2 42164 -rb 80000
```

```
hohmann:
  r1_km = 6678.137
  r2_km = 42164.000
  transfer_a_km = 24421.0685
  transfer_e = 0.726542
  v_circ1_km_s = 7.725760
  v_trans1_km_s = 10.151490
  dv1_km_s = 2.425730
  v_trans2_km_s = 1.607842
  v_circ2_km_s = 3.074666
  dv2_km_s = 1.466824
  dv_total_km_s = 3.892554
  tof_s = 18990.13
  tof_h = 5.2750
bi-elliptic:
  rb_km = 80000.000
  a1_km = 43339.0685
  a2_km = 61082.0000
  dv1_km_s = 2.770786
  dv2_km_s = 0.978331
  dv3_km_s = -0.444067
  dv_total_km_s = 4.193184
  tof_h = 33.3373
radius_ratio = 6.3137
cheaper = hohmann
saving_km_s = -0.300630
```

Total Hohmann Δv is 3.892554 km/s with a 5.2750 h transfer. The
radius ratio 6.3137 is below the ≈ 11.94 bi-elliptic threshold, so
the bi-elliptic option costs more (4.193184 km/s) and takes 33.3373 h.

### Validation against hand calculations

```sh
orbital-mechanics-sim validate
```

```
PASS LEO 400 km period                          got=5553.624271 want=5553.624300 tol=0.01 s
PASS LEO 400 km circular speed                  got=7.668558 want=7.668558 tol=1e-06 km/s
PASS LEO 400 km specific energy                 got=-29.403392 want=-29.403392 tol=1e-06 km2/s2
PASS GEO period at a=42164 km                   got=86163.570551 want=86163.570600 tol=0.01 s
PASS GEO circular speed                         got=3.074666 want=3.074666 tol=1e-06 km/s
PASS Hohmann LEO300->GEO dv1                    got=2.425730 want=2.425730 tol=1e-06 km/s
PASS Hohmann LEO300->GEO dv2                    got=1.466824 want=1.466824 tol=1e-06 km/s
PASS Hohmann LEO300->GEO total dv               got=3.892554 want=3.892554 tol=1e-06 km/s
PASS Hohmann LEO300->GEO TOF                    got=18990.131738 want=18990.130000 tol=0.05 s
PASS Kepler E for M=0.1 e=0.9                   got=0.630844 want=0.630844 tol=1e-09 rad
PASS elements->state->elements->state |dr|      got=0.000000 want=0.000000 tol=1e-06 km
PASS RK4 energy drift, 1 period, 5 s steps      got=0.000000 want=0.000000 tol=1e-06 km2/s2
PASS RK4 angular momentum drift, 1 period       got=0.000000 want=0.000000 tol=0.001 km2/s
13/13 checks passed
```

### Batch mode

```sh
orbital-mechanics-sim batch -in examples/orbits.csv -out examples/output/batch-summary.csv
```

produces one summary row per orbit (period, apsidal altitudes,
energy, angular momentum, radius, speed, state vector). The GEO row
of the real output reads `geo,1436.0595,35777.430,35794.296,-4.726786,129640.2266,42171.924,3.074089,...`
(period 1436.0595 min ≈ one sidereal day). JSON input and output are
supported with `-format json` or a `.json` file name.

## Design decisions

- **Standard library only.** The physics needs nothing beyond `math`;
  CSV/JSON/CLI handling uses `encoding/csv`, `encoding/json`, and
  `flag`. No dependency can break the build.
- **Radians inside, degrees at the boundary.** Library types use SI-
  style angular units; only the CLI and batch files speak degrees,
  converted in exactly one place each.
- **Newton solver with a high-eccentricity start.** `E₀ = π` for
  `e > 0.8` keeps the iteration robust where `1 - e·cos E` is small;
  convergence is checked on the residual of Kepler's equation itself.
- **Singular cases keep the state exact.** For circular/equatorial
  orbits the undefined classical angles fall back to argument of
  latitude / longitude conventions, so elements → state → elements →
  state reproduces the state vector to round-off.
- **Drift is reported, not hidden.** RK4 comparison output includes
  energy and angular-momentum drift; validation bounds them instead
  of pretending they are zero.
- **Hand-computed tests.** Expected values come from the derivations
  in docs/VALIDATION.md, not from captured program output.

## Limitations and future work

- Two-body gravity only: no J2, drag, third-body, or thrust. The RK4
  derivative function is the natural extension point for perturbing
  accelerations.
- Elliptical orbits only (`e < 1`); parabolic/hyperbolic states are
  rejected with an error. Universal-variable propagation would lift
  this.
- Fixed-step RK4; an adaptive integrator (e.g. RK45) would handle
  high-eccentricity periapsis passages more efficiently.
- Transfers assume coplanar circular endpoints and impulsive burns;
  plane changes and finite-burn losses are out of scope.
- No time-system handling (UTC/TT, Earth rotation): states are in an
  abstract inertial frame at an unnamed epoch.

## License

MIT — see [LICENSE](LICENSE).
