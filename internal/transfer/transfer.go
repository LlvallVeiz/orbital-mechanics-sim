// Package transfer computes impulsive transfers between coplanar
// circular orbits: the two-impulse Hohmann transfer and the
// three-impulse bi-elliptic transfer. All speeds come from the
// vis-viva equation; delta-v values are signed (positive = prograde
// burn) and Total is the sum of burn magnitudes.
package transfer

import (
	"fmt"
	"math"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
)

// HohmannResult describes a Hohmann transfer between circular orbits of
// radii R1 and R2.
type HohmannResult struct {
	R1, R2  float64 // circular orbit radii, km
	A       float64 // transfer ellipse semi-major axis, km
	E       float64 // transfer ellipse eccentricity
	VCirc1  float64 // circular speed at R1, km/s
	VCirc2  float64 // circular speed at R2, km/s
	VTrans1 float64 // transfer-ellipse speed at R1, km/s
	VTrans2 float64 // transfer-ellipse speed at R2, km/s
	Dv1     float64 // signed first burn, km/s
	Dv2     float64 // signed second burn, km/s
	Total   float64 // |Dv1| + |Dv2|, km/s
	TOF     float64 // transfer time (half the transfer period), s
}

// Hohmann computes the Hohmann transfer from circular radius r1 to r2.
// The transfer ellipse has a = (r1+r2)/2 and is tangent to both circles;
// the flight time is half its Keplerian period.
func Hohmann(r1, r2, mu float64) (HohmannResult, error) {
	if r1 <= 0 || r2 <= 0 || mu <= 0 {
		return HohmannResult{}, fmt.Errorf("transfer: radii and mu must be positive (r1=%g r2=%g mu=%g)", r1, r2, mu)
	}
	a := (r1 + r2) / 2
	vt1, err := orbit.VisVivaSpeed(r1, a, mu)
	if err != nil {
		return HohmannResult{}, err
	}
	vt2, err := orbit.VisVivaSpeed(r2, a, mu)
	if err != nil {
		return HohmannResult{}, err
	}
	vc1 := orbit.CircularSpeed(r1, mu)
	vc2 := orbit.CircularSpeed(r2, mu)
	res := HohmannResult{
		R1: r1, R2: r2, A: a,
		E:       math.Abs(r2-r1) / (r1 + r2),
		VCirc1:  vc1,
		VCirc2:  vc2,
		VTrans1: vt1,
		VTrans2: vt2,
		Dv1:     vt1 - vc1,
		Dv2:     vc2 - vt2,
		TOF:     orbit.Period(a, mu) / 2,
	}
	res.Total = math.Abs(res.Dv1) + math.Abs(res.Dv2)
	return res, nil
}

// BiEllipticResult describes a bi-elliptic transfer via an intermediate
// apoapsis radius Rb.
type BiEllipticResult struct {
	R1, R2, Rb float64 // start, target, and intermediate radii, km
	A1, A2     float64 // semi-major axes of the two ellipses, km
	Dv1        float64 // signed burn at R1, km/s
	Dv2        float64 // signed burn at Rb, km/s
	Dv3        float64 // signed burn at R2, km/s
	Total      float64 // sum of burn magnitudes, km/s
	TOF        float64 // half-period of ellipse 1 plus half of ellipse 2, s
}

// BiElliptic computes the three-impulse bi-elliptic transfer from r1 to
// r2 through intermediate radius rb. For an outward transfer rb must be
// at least r2; rb = r2 degenerates to the Hohmann transfer (Dv3 = 0).
func BiElliptic(r1, r2, rb, mu float64) (BiEllipticResult, error) {
	if r1 <= 0 || r2 <= 0 || mu <= 0 {
		return BiEllipticResult{}, fmt.Errorf("transfer: radii and mu must be positive (r1=%g r2=%g mu=%g)", r1, r2, mu)
	}
	if rb < math.Max(r1, r2) {
		return BiEllipticResult{}, fmt.Errorf("transfer: intermediate radius %g must be >= max(r1, r2) = %g", rb, math.Max(r1, r2))
	}
	a1 := (r1 + rb) / 2
	a2 := (rb + r2) / 2
	speed := func(r, a float64) (float64, error) { return orbit.VisVivaSpeed(r, a, mu) }
	vt1, err := speed(r1, a1)
	if err != nil {
		return BiEllipticResult{}, err
	}
	vb1, err := speed(rb, a1)
	if err != nil {
		return BiEllipticResult{}, err
	}
	vb2, err := speed(rb, a2)
	if err != nil {
		return BiEllipticResult{}, err
	}
	vt2, err := speed(r2, a2)
	if err != nil {
		return BiEllipticResult{}, err
	}
	res := BiEllipticResult{
		R1: r1, R2: r2, Rb: rb, A1: a1, A2: a2,
		Dv1: vt1 - orbit.CircularSpeed(r1, mu),
		Dv2: vb2 - vb1,
		Dv3: orbit.CircularSpeed(r2, mu) - vt2,
		TOF: orbit.Period(a1, mu)/2 + orbit.Period(a2, mu)/2,
	}
	res.Total = math.Abs(res.Dv1) + math.Abs(res.Dv2) + math.Abs(res.Dv3)
	return res, nil
}

// Comparison pairs a Hohmann transfer with a bi-elliptic alternative.
type Comparison struct {
	Hohmann    HohmannResult
	BiElliptic BiEllipticResult
	Ratio      float64 // r2/r1
	// Cheaper is "hohmann", "bi-elliptic", or "tie" (within 1e-9 km/s).
	Cheaper string
	// SavingKmS is Hohmann.Total − BiElliptic.Total (positive when the
	// bi-elliptic transfer is cheaper).
	SavingKmS float64
}

// Compare computes both transfers for the same endpoints. The
// bi-elliptic transfer can only beat Hohmann for radius ratios above
// about 11.94 (see docs/RESEARCH.md); LEO→GEO has ratio ≈ 6.31.
func Compare(r1, r2, rb, mu float64) (Comparison, error) {
	h, err := Hohmann(r1, r2, mu)
	if err != nil {
		return Comparison{}, err
	}
	b, err := BiElliptic(r1, r2, rb, mu)
	if err != nil {
		return Comparison{}, err
	}
	c := Comparison{Hohmann: h, BiElliptic: b, Ratio: r2 / r1, SavingKmS: h.Total - b.Total}
	switch {
	case math.Abs(c.SavingKmS) <= 1e-9:
		c.Cheaper = "tie"
	case c.SavingKmS > 0:
		c.Cheaper = "bi-elliptic"
	default:
		c.Cheaper = "hohmann"
	}
	return c, nil
}
