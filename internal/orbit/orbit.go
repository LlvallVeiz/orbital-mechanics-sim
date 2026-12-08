// Package orbit defines Keplerian orbital elements and Cartesian state
// vectors for the two-body problem, the conversions between them, and
// the classical derived quantities (period, energy, angular momentum).
//
// Units throughout the project: kilometres, seconds, kilometres per
// second, and radians for angles inside the library. The CLI accepts
// degrees and converts at the boundary.
package orbit

import (
	"errors"
	"fmt"
	"math"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

// Physical constants for Earth. MuEarth is the WGS-84 geocentric
// gravitational constant; see docs/RESEARCH.md for sources.
const (
	// MuEarth is Earth's gravitational parameter μ = GM in km³/s².
	MuEarth = 398600.4418
	// EarthEquatorialRadiusKm is the WGS-84 equatorial radius in km.
	EarthEquatorialRadiusKm = 6378.137
	// SiderealDaySeconds is Earth's rotation period against the stars.
	SiderealDaySeconds = 86164.0905
	// GeoSemiMajorAxisKm is the conventional rounded geostationary radius.
	GeoSemiMajorAxisKm = 42164.0
)

// Elements holds the six classical Keplerian elements of an elliptical
// orbit. Angles are in radians; Nu is the true anomaly at epoch.
type Elements struct {
	A    float64 // semi-major axis, km
	E    float64 // eccentricity, [0, 1)
	I    float64 // inclination, rad
	RAAN float64 // right ascension of ascending node Ω, rad
	ArgP float64 // argument of periapsis ω, rad
	Nu   float64 // true anomaly ν, rad
}

// State is a Cartesian state vector in an inertial frame: position R in
// km and velocity V in km/s.
type State struct {
	R vec.Vec3
	V vec.Vec3
}

// Validate reports whether the elements describe a bound elliptical
// orbit with a positive semi-major axis.
func (el Elements) Validate() error {
	if el.A <= 0 {
		return fmt.Errorf("orbit: semi-major axis %g must be positive", el.A)
	}
	if el.E < 0 || el.E >= 1 {
		return fmt.Errorf("orbit: eccentricity %g outside [0, 1)", el.E)
	}
	if el.I < 0 || el.I > math.Pi {
		return fmt.Errorf("orbit: inclination %g outside [0, π]", el.I)
	}
	return nil
}

// Period returns the Keplerian orbital period T = 2π·√(a³/μ) in seconds.
func Period(a, mu float64) float64 {
	return 2 * math.Pi * math.Sqrt(a*a*a/mu)
}

// MeanMotion returns n = √(μ/a³) in rad/s.
func MeanMotion(a, mu float64) float64 {
	return math.Sqrt(mu / (a * a * a))
}

// CircularSpeed returns √(μ/r), the speed of a circular orbit of radius r.
func CircularSpeed(r, mu float64) float64 {
	return math.Sqrt(mu / r)
}

// VisVivaSpeed returns the speed at radius r on an orbit of semi-major
// axis a: v = √(μ(2/r − 1/a)).
func VisVivaSpeed(r, a, mu float64) (float64, error) {
	sq := mu * (2/r - 1/a)
	if sq < 0 {
		return 0, fmt.Errorf("orbit: radius %g unreachable on orbit a=%g", r, a)
	}
	return math.Sqrt(sq), nil
}

// SemiLatusRectum returns p = a(1−e²) in km.
func (el Elements) SemiLatusRectum() float64 { return el.A * (1 - el.E*el.E) }

// PeriapsisRadius returns r_p = a(1−e) in km.
func (el Elements) PeriapsisRadius() float64 { return el.A * (1 - el.E) }

// ApoapsisRadius returns r_a = a(1+e) in km.
func (el Elements) ApoapsisRadius() float64 { return el.A * (1 + el.E) }

// RadiusAtNu returns r = p/(1 + e·cos ν) in km.
func (el Elements) RadiusAtNu() float64 {
	return el.SemiLatusRectum() / (1 + el.E*math.Cos(el.Nu))
}

// SpecificEnergyFromA returns ε = −μ/(2a) in km²/s².
func SpecificEnergyFromA(a, mu float64) float64 { return -mu / (2 * a) }

// SpecificEnergy returns ε = v²/2 − μ/r for a state vector, in km²/s².
// It is conserved along a two-body trajectory.
func SpecificEnergy(s State, mu float64) float64 {
	return s.V.NormSq()/2 - mu/s.R.Norm()
}

// AngularMomentum returns the specific angular momentum vector h = r × v
// in km²/s. Its magnitude is √(μ·p); its direction is the orbit normal.
func AngularMomentum(s State) vec.Vec3 { return s.R.Cross(s.V) }

// AngularMomentumMagnitude returns |h| = √(μ·a(1−e²)) in km²/s.
func (el Elements) AngularMomentumMagnitude(mu float64) float64 {
	return math.Sqrt(mu * el.SemiLatusRectum())
}

var errDegenerate = errors.New("orbit: degenerate state vector")
