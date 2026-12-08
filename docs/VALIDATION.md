# Validation — hand-computed reference values

Every expected value in the test suite and in the `validate`
subcommand was computed from the formulas below, independently of the
Go code (arithmetic done separately and cross-checked against the
textbook relations in [RESEARCH.md](RESEARCH.md)). Constants:
`μ = 398600.4418 km³/s²`, `R_E = 6378.137 km`.

## 1. Circular LEO at 400 km altitude

`a = R_E + 400 = 6778.137 km`.

- Period: `T = 2π√(a³/μ)`. `a³ = 311408905201.375 km³`,
  `a³/μ = 781255.7954 s²`, `√(a³/μ) = 883.8868 s`,
  `T = 5553.6243 s = 92.5604 min`.
- Circular speed: `v_c = √(μ/a) = √(398600.4418/6778.137) = 7.668558 km/s`.
- Specific energy: `ε = -μ/(2a) = -398600.4418/13556.274 = -29.403392 km²/s²`.
- Angular momentum: `h = √(μa) = 51978.5379 km²/s` (also `a·v_c`).

## 2. Geostationary orbit

Requiring `T = 86164.0905 s` (one sidereal day) and inverting
Kepler's third law, `a = (μ(T/2π)²)^(1/3) = 42164.1696 km`. The code
uses the conventional rounded radius `a = 42164 km`, for which

- `T = 2π√(42164³/μ) = 86163.5706 s` (0.52 s below the sidereal day,
  purely from rounding the radius);
- `v_c = √(μ/42164) = 3.074666 km/s`;
- altitude `= 42164 - 6378.137 = 35785.863 km`.

## 3. Eccentric test orbit (a = 10000 km, e = 0.2)

- `r_p = a(1-e) = 8000 km`, `r_a = a(1+e) = 12000 km`.
- `T = 2π√(10000³/μ) = 9952.01 s`.
- Vis-viva at periapsis: `v_p = √(μ(2/8000 - 1/10000)) = 7.732404 km/s`.
- Vis-viva at apoapsis: `v_a = √(μ(2/12000 - 1/10000)) = 5.154936 km/s`.
- Check: `r_p·v_p = 61859.23 = r_a·v_a` (angular momentum conserved).
- `ε = -μ/(2a) = -19.9300 km²/s²`, `h = √(μa(1-e²)) = 61859.2292 km²/s`.

Hand state vectors used in the conversion tests: periapsis
`r = (8000, 0, 0)`, `v = (0, 7.732404, 0)`; apoapsis
`r = (-12000, 0, 0)`, `v = (0, -5.154936, 0)` (equatorial, ω = 0).

## 4. Hohmann transfer LEO 300 km → GEO

`r₁ = 6678.137 km`, `r₂ = 42164 km`, `a_t = (r₁+r₂)/2 = 24421.0685 km`.

- `v_c1 = √(μ/r₁) = 7.725760 km/s`.
- `v_t1 = √(μ(2/r₁ - 1/a_t))`: `2/r₁ - 1/a_t = 2.585365×10⁻⁴ km⁻¹`,
  `μ·(…) = 103.052752 km²/s²`, `v_t1 = 10.151490 km/s`.
- `Δv₁ = v_t1 - v_c1 = 2.425730 km/s`.
- `v_t2 = √(μ(2/r₂ - 1/a_t))`: `2/r₂ - 1/a_t = 6.485581×10⁻⁶ km⁻¹`,
  `μ·(…) = 2.585155 km²/s²`, `v_t2 = 1.607842 km/s`.
- `v_c2 = 3.074666 km/s`, `Δv₂ = v_c2 - v_t2 = 1.466824 km/s`.
- Total `Δv = 3.892554 km/s`.
- `TOF = π√(a_t³/μ) = 18990.13 s = 5.2750 h`.
- Radius ratio `r₂/r₁ = 6.3137 < 11.94`, so Hohmann beats any
  bi-elliptic alternative for this transfer.

Bi-elliptic check with `r_b = 80000 km` (`a₁ = 43339.0685 km`,
`a₂ = 61082 km`), all speeds from vis-viva: burns `2.770786`,
`0.978331`, `-0.444067 km/s`, total `4.193184 km/s` — more expensive
than Hohmann, as the ratio predicts.

## 5. Kepler's equation solver

Newton iteration `E ← E - (E - e·sinE - M)/(1 - e·cosE)` for
`M = 1.0`, `e = 0.5`, starting at `E₀ = M`:

| k | E_k | residual E - e·sinE - M |
|---|-----|--------------------------|
| 0 | 1.0000000000 | -4.207×10⁻¹ |
| 1 | 1.5764693527 | 7.648×10⁻² |
| 2 | 1.5002082686 | 1.453×10⁻³ |
| 3 | 1.4987017207 | 5.660×10⁻⁷ |
| 4 | 1.4987011335 | 8.6×10⁻¹⁴ |

So `E = 1.4987011335 rad`, and
`ν = 2·atan2(√1.5·sin(E/2), √0.5·cos(E/2)) = 2.0308062148 rad`.
High-eccentricity reference: `M = 0.1`, `e = 0.9` gives
`E = 0.6308435276 rad` (residual < 10⁻¹⁶); `M = 3.0`, `e = 0.7`
gives `E = 3.0582631617 rad`.

## 6. Propagation checks (no hand value — invariants)

- **Analytic closure:** propagating any state by exactly one period
  must return the starting state; by half a period from periapsis it
  must reach the hand-computed apoapsis state of §3.
- **Round trip:** elements → state → elements → state must reproduce
  the state; the `validate` run reports the position error
  (tolerance 10⁻⁶ km).
- **RK4 conservation:** over one period of the §3 orbit with 5 s
  steps, RK4's energy and angular-momentum drift are bounded
  (tolerances 10⁻⁶ km²/s² and 10⁻³ km²/s) rather than zero — RK4 is
  not symplectic, so the test checks the drift is small and that
  halving the step reduces the position error against the analytic
  solution (fourth-order convergence).
