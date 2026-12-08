// Package propagate advances two-body states in time, analytically via
// Kepler's equation and numerically via fixed-step RK4 integration of
// r” = −μr/r³. The analytic path is exact for the two-body problem; the
// RK4 path exists for comparison and as the extension point for
// perturbations.
package propagate

import (
	"fmt"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/kepler"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
)

// Analytic propagates a state by dt seconds using Kepler's equation:
// the elements are recovered, the mean anomaly advances by n·dt, and
// the new true anomaly gives the new state. Only M changes; the other
// five elements are constants of the two-body problem.
func Analytic(s orbit.State, dt, mu float64) (orbit.State, error) {
	el, err := orbit.StateToElements(s, mu)
	if err != nil {
		return orbit.State{}, err
	}
	return AnalyticElements(el, dt, mu)
}

// AnalyticElements propagates elements by dt seconds and returns the
// resulting state vector.
func AnalyticElements(el orbit.Elements, dt, mu float64) (orbit.State, error) {
	if err := el.Validate(); err != nil {
		return orbit.State{}, err
	}
	m0 := kepler.TrueToMean(el.Nu, el.E)
	m := m0 + orbit.MeanMotion(el.A, mu)*dt
	nu, err := kepler.MeanToTrue(m, el.E)
	if err != nil {
		return orbit.State{}, err
	}
	el.Nu = nu
	return orbit.ElementsToState(el, mu)
}

// Comparison holds the agreement between the analytic and RK4
// propagators over the same interval, plus RK4 invariant drift.
type Comparison struct {
	Analytic       orbit.State
	Numeric        orbit.State
	PositionDiffKm float64 // |r_rk4 − r_analytic|, km
	VelocityDiff   float64 // |v_rk4 − v_analytic|, km/s
	EnergyDrift    float64 // ε_rk4(end) − ε(start), km²/s²
	AngMomDrift    float64 // |h_rk4(end)| − |h(start)|, km²/s
	Steps          int     // RK4 steps taken
}

// Compare propagates s by dt seconds with both methods. step is the
// RK4 step size in seconds (its sign is ignored; the direction follows
// dt). It returns an error for a non-positive step.
func Compare(s orbit.State, dt, step, mu float64) (Comparison, error) {
	if step <= 0 {
		return Comparison{}, fmt.Errorf("propagate: step %g must be positive", step)
	}
	analytic, err := Analytic(s, dt, mu)
	if err != nil {
		return Comparison{}, err
	}
	numeric, steps, err := RK4(s, dt, step, mu)
	if err != nil {
		return Comparison{}, err
	}
	return Comparison{
		Analytic:       analytic,
		Numeric:        numeric,
		PositionDiffKm: numeric.R.Sub(analytic.R).Norm(),
		VelocityDiff:   numeric.V.Sub(analytic.V).Norm(),
		EnergyDrift:    orbit.SpecificEnergy(numeric, mu) - orbit.SpecificEnergy(s, mu),
		AngMomDrift:    orbit.AngularMomentum(numeric).Norm() - orbit.AngularMomentum(s).Norm(),
		Steps:          steps,
	}, nil
}
