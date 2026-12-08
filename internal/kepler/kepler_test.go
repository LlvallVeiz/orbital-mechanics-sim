package kepler

import (
	"math"
	"testing"
)

// Expected values below were computed independently of this package by
// solving M = E - e·sin(E) with a separate Newton iteration and by the
// closed-form anomaly conversions; see docs/VALIDATION.md.
func TestSolveKeplerKnownValues(t *testing.T) {
	tests := []struct {
		name string
		m, e float64
		want float64 // eccentric anomaly, rad
	}{
		{"circular", 1.234, 0, 1.234},
		{"zero mean anomaly", 0, 0.3, 0},
		{"M=1 e=0.5", 1.0, 0.5, 1.4987011335},
		{"M=0.1 e=0.9 high eccentricity", 0.1, 0.9, 0.6308435276},
		{"M=3 e=0.7", 3.0, 0.7, 3.0582631617},
		{"apoapsis M=pi", math.Pi, 0.4, math.Pi},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			E, _, err := SolveKepler(tc.m, tc.e)
			if err != nil {
				t.Fatal(err)
			}
			if math.Abs(E-tc.want) > 1e-9 {
				t.Fatalf("E: got %.12f, want %.12f", E, tc.want)
			}
			// Residual of Kepler's equation must vanish.
			resid := E - tc.e*math.Sin(E) - NormalizeAngle(tc.m)
			if math.Abs(resid) > 1e-12 {
				t.Fatalf("residual %g exceeds 1e-12", resid)
			}
		})
	}
}

func TestSolveKeplerWrapsMeanAnomaly(t *testing.T) {
	// M and M + 4π describe the same point on the orbit.
	a, _, err := SolveKepler(1.0, 0.5)
	if err != nil {
		t.Fatal(err)
	}
	b, _, err := SolveKepler(1.0+4*math.Pi, 0.5)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(a-b) > 1e-12 {
		t.Fatalf("wrapped solutions differ: %v vs %v", a, b)
	}
}

func TestSolveKeplerRejectsBadEccentricity(t *testing.T) {
	for _, e := range []float64{-0.1, 1, 1.5} {
		if _, _, err := SolveKepler(1, e); err == nil {
			t.Fatalf("e=%g: want error, got nil", e)
		}
	}
}

func TestAnomalyConversions(t *testing.T) {
	// For M=1, e=0.5 the independent solution gives E=1.4987011335 and
	// ν = 2·atan2(√1.5·sin(E/2), √0.5·cos(E/2)) = 2.0308062148.
	nu, err := MeanToTrue(1.0, 0.5)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(nu-2.0308062148) > 1e-9 {
		t.Fatalf("nu: got %.12f, want 2.0308062148", nu)
	}
	// Round trip ν -> M must return the starting mean anomaly.
	if got := TrueToMean(nu, 0.5); math.Abs(got-1.0) > 1e-12 {
		t.Fatalf("round trip M: got %.12f, want 1", got)
	}
	// Periapsis and apoapsis are fixed points of every conversion.
	for _, e := range []float64{0, 0.2, 0.9} {
		if got := EccentricToTrue(0, e); got != 0 {
			t.Fatalf("e=%g periapsis: got %v", e, got)
		}
		if got := EccentricToTrue(math.Pi, e); math.Abs(got-math.Pi) > 1e-12 {
			t.Fatalf("e=%g apoapsis: got %v", e, got)
		}
	}
}

func TestAnomalyRoundTripGrid(t *testing.T) {
	for _, e := range []float64{0, 0.1, 0.5, 0.9, 0.99} {
		for deg := 0.0; deg < 360; deg += 15 {
			m := deg * math.Pi / 180
			nu, err := MeanToTrue(m, e)
			if err != nil {
				t.Fatal(err)
			}
			back := TrueToMean(nu, e)
			diff := math.Abs(NormalizeAngle(back) - NormalizeAngle(m))
			if diff > 1e-9 && math.Abs(diff-2*math.Pi) > 1e-9 {
				t.Fatalf("e=%g M=%v: round trip gave %v", e, m, back)
			}
		}
	}
}

func TestNormalizeAngle(t *testing.T) {
	tests := []struct{ in, want float64 }{
		{0, 0},
		{math.Pi, math.Pi},
		{-math.Pi / 2, 3 * math.Pi / 2},
		{5 * math.Pi, math.Pi},
	}
	for _, tc := range tests {
		if got := NormalizeAngle(tc.in); math.Abs(got-tc.want) > 1e-12 {
			t.Fatalf("NormalizeAngle(%v): got %v, want %v", tc.in, got, tc.want)
		}
	}
}
