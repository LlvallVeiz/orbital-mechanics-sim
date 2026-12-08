# Research notes — orbital-mechanics-sim

This document records the theory behind the simulator and the sources
that were actually consulted while building it. Every reference below
was opened or found through a web search during development; URLs are
copied verbatim from those results. Hand-computed validation values
live in [VALIDATION.md](VALIDATION.md).

## 1. The two-body problem

The simulator models a spacecraft as a point mass moving under the
gravity of a single spherical central body. The equation of motion is

```
r'' = -μ r / r³,   μ = G·M
```

where `r` is the position vector from the central body's centre and
`μ` is the gravitational parameter. This is the classical two-body
(Kepler) problem: the trajectory is a conic section with the central
body at one focus, and the motion obeys Kepler's three laws — the
orbit is an ellipse (first law), the radius vector sweeps equal areas
in equal times (second law, equivalent to conservation of angular
momentum), and the period satisfies `T² = 4π²a³/μ` (third law). The
NASA Goddard "How Orbital Motion is Calculated" page derives the
working relations used here, including `M = E - e·sin E` and
`r = a(1 - e·cos E)` [1]. Standard textbook treatments of the same
material are Vallado & McClain, *Fundamentals of Astrodynamics and
Applications* [2], and Bate, Mueller & White, *Fundamentals of
Astrodynamics* (1971), whose state-vector/element conversion sequence
is reviewed in the sources at [3] and [4].

Two quantities are conserved along any two-body trajectory and are
used as diagnostics throughout the project:

- specific mechanical energy `ε = v²/2 - μ/r = -μ/(2a)`;
- specific angular momentum `h = r × v`, with `|h| = √(μ·p)` and
  `p = a(1 - e²)` the semi-latus rectum.

## 2. Keplerian elements and state vectors

An elliptical orbit plus a position on it needs six numbers. The
classical set used here is `(a, e, i, Ω, ω, ν)`: semi-major axis,
eccentricity, inclination, right ascension of the ascending node,
argument of periapsis, and true anomaly. The equivalent Cartesian
description is the state vector `(r, v)`. Converting elements to a
state uses the perifocal frame,

```
r_pqw = r·(cos ν, sin ν, 0),        r = p / (1 + e·cos ν)
v_pqw = √(μ/p)·(-sin ν, e + cos ν, 0)
```

followed by the rotation `R3(Ω)·R1(i)·R3(ω)` into the inertial frame.
The inverse conversion computes `h = r × v`, the node vector
`n = K × h`, and the eccentricity vector `e = (v × h)/μ - r̂`, then
recovers each angle with quadrant checks — the standard sequence
summarised in [3] and [4]. Circular (`e → 0`) and equatorial
(`i → 0`) orbits make some classical angles undefined; the code adopts
the usual conventions (argument of latitude / true longitude,
longitude of periapsis) so the state vector still round-trips.

## 3. Kepler's equation and analytic propagation

Time enters through the mean anomaly `M = M₀ + n(t - t₀)` with mean
motion `n = √(μ/a³)`. Position requires the eccentric anomaly `E`
from Kepler's equation `M = E - e·sin E`, which has no closed-form
solution and is solved by iteration [1][5]. This project uses
Newton's method,

```
E ← E - (E - e·sin E - M) / (1 - e·cos E),
```

starting from `E₀ = M` for `e ≤ 0.8` and `E₀ = π` above that, where
the derivative `1 - e·cos E` is small near `E = 0` and `M` is a poor
start [5]. The true anomaly follows without quadrant ambiguity from
`ν = 2·atan2(√(1+e)·sin(E/2), √(1-e)·cos(E/2))` [5]. Analytic
propagation then only advances `M`; the other five elements are
constants, so the method has no error accumulation over long arcs
[6].

## 4. Numerical propagation with RK4

The numerical propagator integrates the first-order form
`(r, v)' = (v, -μr/r³)` with the classical fourth-order Runge–Kutta
method: four derivative evaluations per step, weighted 1:2:2:1 [6].
MIT's Kepler-problem problem set uses the same scheme and checks
energy and angular-momentum conservation and orbit closure, which is
exactly how RK4 is validated here [7]. RK4 is not symplectic: its
energy error drifts slowly and systematically, so long integrations
need small steps or a different integrator; the comparison subcommand
reports the drift explicitly instead of hiding it [6].

## 5. Hohmann and bi-elliptic transfers

Between two coplanar circular orbits, the minimum-energy two-impulse
transfer is the Hohmann ellipse tangent to both circles, with
`a_t = (r₁ + r₂)/2`. Both burns follow from the vis-viva equation
`v² = μ(2/r - 1/a)`, and the flight time is half the transfer
ellipse's period [8]. The three-impulse bi-elliptic transfer goes out
to an intermediate radius `r_b` first; it beats Hohmann only for
radius ratios `r₂/r₁` above about 11.94 (and for every choice of
`r_b` only above about 15.58), at the cost of much longer flight
times [9]. LEO→GEO has ratio ≈ 6.31, so Hohmann wins there — the
simulator's comparison mode demonstrates both regimes.

## 6. Constants

Earth's gravitational parameter is taken as the WGS-84 geocentric
value `μ = 398600.4418 km³/s²` (3.986004418×10¹⁴ m³/s²) [10], with
equatorial radius `R_E = 6378.137 km`. A geostationary orbit must
match Earth's sidereal rotation period of 86164 s (23 h 56 min 4 s);
inverting Kepler's third law then gives a radius of about 42164 km
from Earth's centre, i.e. about 35786 km altitude [11][12]. The code
uses the conventional rounded value 42164 km, whose Keplerian period
is 86163.5706 s — within 0.52 s of the sidereal day (see
VALIDATION.md).

## References

1. "How Orbital Motion is Calculated" — NASA Goddard Space Flight Center (ISTP Historical Pages). https://pwg.gsfc.nasa.gov/stargaze/Smotion.htm
2. David A. Vallado, *Fundamentals of Astrodynamics and Applications* (Springer, 2001; bibliographic record). https://books.google.com/books?id=PJLlWzMBKjkC
3. "SPA219 Orbital Mechanics — Astrodynamics: From Two-Body Motion to Cislunar Trajectories" (conversion sequence; cites Bate, Mueller & White 1971 and Curtis). https://university2u.com/space-aerospace/astrodynamics/papers/astro-1/
4. "Computing classical orbital elements with improved efficiency and accuracy" (review of the state-vector to classical-elements algorithm; cites Bate et al. 1971, Vallado & McClain 2007). https://www.sciencedirect.com/science/article/pii/S0273117724012948
5. "Orbits and Kepler's Equation" — NEXUS EDU navigation course (Newton solver, starting guesses, anomaly conversion). https://getnexusedu.com/course/navigation/5/orbits-and-keplers-equation
6. "Propagation" — NEXUS EDU orbital mechanics course (analytic vs numerical propagation, RK4 weights, energy drift). https://getnexusedu.com/course/orbital-mechanics/4/propagation
7. MIT 8.282J/12.402J Computational Problem Set 1, "The Kepler Problem" (RK4 integration, conservation checks). https://old.ocw.mit.edu/courses/physics/8-282j-introduction-to-astronomy-spring-2006/assignments/compset1.pdf
8. "Hohmann Transfer Orbit" — CRV Science Wiki (vis-viva derivation of Δv₁, Δv₂, transfer time). https://crvscience.com/wiki/hohmann-transfer-orbit
9. "Going too far in order to arrive cheaply" — Astronomy & Celestial Mechanics (bi-elliptic vs Hohmann thresholds 11.94 / 15.58). https://www.astronomy-celestial-mechanics.com/essays/going-too-far-in-order-to-arrive-cheaply/
10. "Standard gravitational parameter" (Earth μ = 3.986004418×10¹⁴ m³/s²). https://en.wikipedia.org/wiki/Standard_gravitational_parameter
11. "8.1: Weather Satellites" — Practical Meteorology (Stull), Geosciences LibreTexts (geostationary radius from the sidereal day). https://geo.libretexts.org/Bookshelves/Meteorology_and_Climate_Science/Practical_Meteorology_(Stull)/08:_Satellites_and_Radar/8.01:_Weather_Satellites
12. "Geostationary orbit: altitude, distance and speed" — FizziQ (42164 km radius, 86164 s period, 3.07 km/s). https://www.fizziq.org/en/glossary/geostationary-orbit/
