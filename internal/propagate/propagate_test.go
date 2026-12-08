package propagate

import (
	"math"
	"testing"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

func deg(d float64) float64 { return d * math.Pi / 180 }

func eccentricState(t *testing.T) orbit.State {
	t.Helper()
	s, err := orbit.ElementsToState(orbit.Elements{
		A: 10000, E: 0.2, I: deg(30), RAAN: deg(80), ArgP: deg(45), Nu: 0,
	}, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	return s
}

func TestAnalyticFullPeriodReturnsToStart(t *testing.T) {
	// After exactly one period T = 9952.01 s (a=10000 km) the analytic
	// propagator must return the starting state to round-off.
	s := eccentricState(t)
	T := orbit.Period(10000, orbit.MuEarth)
	got, err := Analytic(s, T, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if dr := got.R.Sub(s.R).Norm(); dr > 1e-6 {
		t.Fatalf("position after one period off by %g km", dr)
	}
	if dv := got.V.Sub(s.V).Norm(); dv > 1e-9 {
		t.Fatalf("velocity after one period off by %g km/s", dv)
	}
}

func TestAnalyticHalfPeriodPeriapsisToApoapsis(t *testing.T) {
	// Equatorial a=10000, e=0.2 from periapsis: half a period later the
	// state is the hand-computed apoapsis state r=(-12000,0,0),
	// v=(0,-5.154936,0).
	s, err := orbit.ElementsToState(orbit.Elements{A: 10000, E: 0.2}, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	got, err := Analytic(s, orbit.Period(10000, orbit.MuEarth)/2, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	want := orbit.State{R: vec.Vec3{X: -12000}, V: vec.Vec3{Y: -5.154936}}
	if dr := got.R.Sub(want.R).Norm(); dr > 1e-6 {
		t.Fatalf("apoapsis position: got %v", got.R)
	}
	if dv := got.V.Sub(want.V).Norm(); dv > 1e-6 {
		t.Fatalf("apoapsis velocity: got %v", got.V)
	}
}

func TestAnalyticBackwardForward(t *testing.T) {
	s := eccentricState(t)
	fwd, err := Analytic(s, 3000, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	back, err := Analytic(fwd, -3000, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if dr := back.R.Sub(s.R).Norm(); dr > 1e-6 {
		t.Fatalf("backward propagation off by %g km", dr)
	}
}

func TestRK4ConservesEnergyAndAngularMomentum(t *testing.T) {
	// One full period of the a=10000, e=0.2 orbit with 5 s steps.
	// RK4 is not symplectic, so drift is small but nonzero; the test
	// bounds it rather than requiring exact conservation.
	s := eccentricState(t)
	T := orbit.Period(10000, orbit.MuEarth)
	got, steps, err := RK4(s, T, 5, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if steps <= 0 {
		t.Fatal("no RK4 steps taken")
	}
	dE := orbit.SpecificEnergy(got, orbit.MuEarth) - orbit.SpecificEnergy(s, orbit.MuEarth)
	if math.Abs(dE) > 1e-6 {
		t.Fatalf("energy drift over one period: %g km^2/s^2", dE)
	}
	dh := orbit.AngularMomentum(got).Norm() - orbit.AngularMomentum(s).Norm()
	if math.Abs(dh) > 1e-3 {
		t.Fatalf("angular momentum drift over one period: %g km^2/s", dh)
	}
	// RK4 and analytic positions after one period agree closely.
	if dr := got.R.Sub(s.R).Norm(); dr > 0.01 {
		t.Fatalf("RK4 position after one period off by %g km", dr)
	}
}

func TestRK4ConvergesWithSmallerStep(t *testing.T) {
	// Halving the step must reduce the position error against the
	// analytic solution (fourth-order method: roughly 16x per halving).
	s := eccentricState(t)
	dt := orbit.Period(10000, orbit.MuEarth) / 4
	errAt := func(step float64) float64 {
		c, err := Compare(s, dt, step, orbit.MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		return c.PositionDiffKm
	}
	coarse := errAt(40)
	fine := errAt(20)
	if !(fine < coarse) {
		t.Fatalf("step halving did not reduce error: 40s=%g km, 20s=%g km", coarse, fine)
	}
	if fine > 0.01 {
		t.Fatalf("20 s step error unexpectedly large: %g km", fine)
	}
}

func TestCompareReportsDrift(t *testing.T) {
	s := eccentricState(t)
	c, err := Compare(s, 2488, 5, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if c.Steps != 498 { // ceil(2488/5)
		t.Fatalf("steps: got %d, want 498", c.Steps)
	}
	if c.PositionDiffKm > 0.01 {
		t.Fatalf("analytic/RK4 disagreement: %g km", c.PositionDiffKm)
	}
	if math.Abs(c.EnergyDrift) > 1e-7 {
		t.Fatalf("energy drift: %g", c.EnergyDrift)
	}
}

func TestRK4Samples(t *testing.T) {
	s := eccentricState(t)
	states, times, err := RK4Samples(s, 1000, 10, 250, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if len(states) != len(times) || len(states) < 5 {
		t.Fatalf("samples: %d states, %d times", len(states), len(times))
	}
	if times[0] != 0 || times[len(times)-1] != 1000 {
		t.Fatalf("sample times: %v", times)
	}
	// Radius stays within [r_p, r_a] = [8000, 12000] km.
	for _, st := range states {
		if r := st.R.Norm(); r < 7999 || r > 12001 {
			t.Fatalf("sample radius %v outside apsidal range", r)
		}
	}
}

func TestPropagateErrors(t *testing.T) {
	s := eccentricState(t)
	if _, _, err := RK4(s, 100, 0, orbit.MuEarth); err == nil {
		t.Fatal("zero step: want error, got nil")
	}
	if _, err := Compare(s, 100, -5, orbit.MuEarth); err == nil {
		t.Fatal("negative step: want error, got nil")
	}
	if _, err := Analytic(orbit.State{}, 100, orbit.MuEarth); err == nil {
		t.Fatal("zero state: want error, got nil")
	}
	// dt=0 is the identity for both propagators.
	got, steps, err := RK4(s, 0, 10, orbit.MuEarth)
	if err != nil || steps != 0 || got != s {
		t.Fatalf("dt=0 RK4: steps=%d err=%v", steps, err)
	}
}
