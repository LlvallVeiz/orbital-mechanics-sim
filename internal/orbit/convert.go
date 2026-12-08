package orbit

import (
	"fmt"
	"math"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/kepler"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

// Singular-case thresholds for the classical elements. Below these the
// node line or the periapsis direction is numerically meaningless and
// the conventional fallbacks documented on StateToElements apply.
const (
	circularTol   = 1e-8
	equatorialTol = 1e-8
)

// ElementsToState converts Keplerian elements to a Cartesian state
// vector in the inertial (ECI) frame.
//
// The position and velocity are first formed in the perifocal frame,
// r = r(cos ν, sin ν, 0) and v = √(μ/p)·(−sin ν, e + cos ν, 0), then
// rotated to the inertial frame by R3(Ω)·R1(i)·R3(ω).
func ElementsToState(el Elements, mu float64) (State, error) {
	if err := el.Validate(); err != nil {
		return State{}, err
	}
	if mu <= 0 {
		return State{}, fmt.Errorf("orbit: mu %g must be positive", mu)
	}
	p := el.SemiLatusRectum()
	r := el.RadiusAtNu()
	cosNu, sinNu := math.Cos(el.Nu), math.Sin(el.Nu)
	rPQW := vec.Vec3{X: r * cosNu, Y: r * sinNu}
	factor := math.Sqrt(mu / p)
	vPQW := vec.Vec3{X: -factor * sinNu, Y: factor * (el.E + cosNu)}
	return State{
		R: rotatePerifocalToECI(rPQW, el.RAAN, el.I, el.ArgP),
		V: rotatePerifocalToECI(vPQW, el.RAAN, el.I, el.ArgP),
	}, nil
}

// rotatePerifocalToECI applies R3(Ω)·R1(i)·R3(ω) to a perifocal vector.
func rotatePerifocalToECI(v vec.Vec3, raan, inc, argp float64) vec.Vec3 {
	cO, sO := math.Cos(raan), math.Sin(raan)
	ci, si := math.Cos(inc), math.Sin(inc)
	cw, sw := math.Cos(argp), math.Sin(argp)
	// Rows of R3(Ω)R1(i)R3(ω).
	m00 := cO*cw - sO*sw*ci
	m01 := -cO*sw - sO*cw*ci
	m02 := sO * si
	m10 := sO*cw + cO*sw*ci
	m11 := -sO*sw + cO*cw*ci
	m12 := -cO * si
	m20 := sw * si
	m21 := cw * si
	m22 := ci
	return vec.Vec3{
		X: m00*v.X + m01*v.Y + m02*v.Z,
		Y: m10*v.X + m11*v.Y + m12*v.Z,
		Z: m20*v.X + m21*v.Y + m22*v.Z,
	}
}

// StateToElements converts a Cartesian state vector to Keplerian
// elements. Only bound (elliptical) orbits are supported; a state with
// non-negative specific energy returns an error.
//
// Singular cases follow the usual conventions so that the round trip
// elements → state → elements → state preserves the state vector:
//   - circular (e < 1e-8): ArgP = 0 and Nu is the argument of latitude
//     (true longitude for an equatorial orbit);
//   - equatorial (i < 1e-8): RAAN = 0 and ArgP is the longitude of
//     periapsis measured from the inertial x-axis.
func StateToElements(s State, mu float64) (Elements, error) {
	if mu <= 0 {
		return Elements{}, fmt.Errorf("orbit: mu %g must be positive", mu)
	}
	r := s.R.Norm()
	if r == 0 {
		return Elements{}, errDegenerate
	}
	h := AngularMomentum(s)
	hMag := h.Norm()
	if hMag == 0 {
		return Elements{}, errDegenerate
	}
	energy := SpecificEnergy(s, mu)
	if energy >= 0 {
		return Elements{}, fmt.Errorf("orbit: state is not elliptical (specific energy %g >= 0)", energy)
	}
	a := -mu / (2 * energy)

	// Eccentricity vector e = (v × h)/μ − r̂; points at periapsis.
	eVec := s.V.Cross(h).Scale(1 / mu).Sub(s.R.Scale(1 / r))
	e := eVec.Norm()

	inc := math.Acos(clamp(h.Z/hMag, -1, 1))

	// Node vector n = K × h with K = (0,0,1).
	n := vec.Vec3{X: -h.Y, Y: h.X}
	nMag := n.Norm()

	equatorial := inc < equatorialTol || inc > math.Pi-equatorialTol
	circular := e < circularTol

	var raan, argp, nu float64
	switch {
	case circular && equatorial:
		raan, argp = 0, 0
		nu = kepler.NormalizeAngle(math.Atan2(s.R.Y, s.R.X))
		if inc > math.Pi/2 {
			// Retrograde equatorial: measure longitude against motion.
			nu = kepler.NormalizeAngle(math.Atan2(-s.R.Y, s.R.X))
		}
	case circular:
		raan = nodeAngle(n, nMag)
		argp = 0
		ang, err := vec.AngleBetween(n, s.R)
		if err != nil {
			return Elements{}, err
		}
		nu = ang
		if s.R.Z < 0 {
			nu = 2*math.Pi - ang
		}
	case equatorial:
		raan = 0
		argp = kepler.NormalizeAngle(math.Atan2(eVec.Y, eVec.X))
		if inc > math.Pi/2 {
			argp = kepler.NormalizeAngle(math.Atan2(-eVec.Y, eVec.X))
		}
		nu = trueAnomaly(eVec, s)
	default:
		raan = nodeAngle(n, nMag)
		ang, err := vec.AngleBetween(n, eVec)
		if err != nil {
			return Elements{}, err
		}
		argp = ang
		if eVec.Z < 0 {
			argp = 2*math.Pi - ang
		}
		nu = trueAnomaly(eVec, s)
	}

	el := Elements{A: a, E: e, I: inc, RAAN: raan, ArgP: argp, Nu: kepler.NormalizeAngle(nu)}
	if err := el.Validate(); err != nil {
		return Elements{}, err
	}
	return el, nil
}

// nodeAngle returns Ω from the node vector, in [0, 2π).
func nodeAngle(n vec.Vec3, nMag float64) float64 {
	ang := math.Acos(clamp(n.X/nMag, -1, 1))
	if n.Y < 0 {
		ang = 2*math.Pi - ang
	}
	return ang
}

// trueAnomaly returns ν from the eccentricity vector and the state,
// using the sign of r·v to place ν in the correct half of the orbit.
func trueAnomaly(eVec vec.Vec3, s State) float64 {
	ang, err := vec.AngleBetween(eVec, s.R)
	if err != nil {
		return 0
	}
	if s.R.Dot(s.V) < 0 {
		ang = 2*math.Pi - ang
	}
	return ang
}

func clamp(x, lo, hi float64) float64 {
	return math.Max(lo, math.Min(hi, x))
}
