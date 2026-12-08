// Package kepler solves Kepler's equation M = E - e·sin(E) for elliptical
// orbits (0 <= e < 1) and converts between mean, eccentric, and true
// anomaly. All angles are in radians.
package kepler

import (
	"errors"
	"fmt"
	"math"
)

// Tolerance is the Newton convergence threshold on |E - e·sin(E) - M|.
const Tolerance = 1e-12

// MaxIterations bounds the Newton loop; convergence for e < 1 is normally
// reached in well under 20 iterations.
const MaxIterations = 100

// NormalizeAngle wraps an angle to [0, 2π).
func NormalizeAngle(a float64) float64 {
	a = math.Mod(a, 2*math.Pi)
	if a < 0 {
		a += 2 * math.Pi
	}
	return a
}

// SolveKepler returns the eccentric anomaly E solving M = E - e·sin(E)
// for 0 <= e < 1, together with the number of Newton iterations used.
//
// The iteration is E ← E - (E - e·sin E - M)/(1 - e·cos E). The starting
// guess is M for e <= 0.8 and π for higher eccentricities, where the
// derivative 1 - e·cos E is small near E = 0 and M is a poor start.
// M is first wrapped to [0, 2π), so E is returned in the same range.
func SolveKepler(m, e float64) (float64, int, error) {
	if e < 0 || e >= 1 {
		return 0, 0, fmt.Errorf("kepler: eccentricity %g outside [0, 1)", e)
	}
	m = NormalizeAngle(m)
	if e == 0 {
		return m, 0, nil
	}
	E := m
	if e > 0.8 {
		E = math.Pi
	}
	for i := 1; i <= MaxIterations; i++ {
		f := E - e*math.Sin(E) - m
		if math.Abs(f) < Tolerance {
			return NormalizeAngle(E), i - 1, nil
		}
		E -= f / (1 - e*math.Cos(E))
	}
	if math.Abs(E-e*math.Sin(E)-m) < Tolerance {
		return NormalizeAngle(E), MaxIterations, nil
	}
	return 0, MaxIterations, errors.New("kepler: Newton iteration did not converge")
}

// EccentricToTrue converts eccentric anomaly E to true anomaly ν using
// ν = 2·atan2(√(1+e)·sin(E/2), √(1-e)·cos(E/2)), which is free of
// quadrant ambiguity. The result is in [0, 2π).
func EccentricToTrue(E, e float64) float64 {
	nu := 2 * math.Atan2(math.Sqrt(1+e)*math.Sin(E/2), math.Sqrt(1-e)*math.Cos(E/2))
	return NormalizeAngle(nu)
}

// TrueToEccentric converts true anomaly ν to eccentric anomaly E using
// E = 2·atan2(√(1-e)·sin(ν/2), √(1+e)·cos(ν/2)). The result is in [0, 2π).
func TrueToEccentric(nu, e float64) float64 {
	E := 2 * math.Atan2(math.Sqrt(1-e)*math.Sin(nu/2), math.Sqrt(1+e)*math.Cos(nu/2))
	return NormalizeAngle(E)
}

// TrueToMean converts true anomaly ν to mean anomaly M = E - e·sin(E).
func TrueToMean(nu, e float64) float64 {
	E := TrueToEccentric(nu, e)
	return NormalizeAngle(E - e*math.Sin(E))
}

// MeanToTrue converts mean anomaly M to true anomaly ν via SolveKepler.
func MeanToTrue(m, e float64) (float64, error) {
	E, _, err := SolveKepler(m, e)
	if err != nil {
		return 0, err
	}
	return EccentricToTrue(E, e), nil
}
