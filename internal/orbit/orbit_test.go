package orbit

import (
	"math"
	"testing"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

// Hand-computed reference values (μ = 398600.4418 km³/s²,
// R_E = 6378.137 km), derived in docs/VALIDATION.md from
// T = 2π√(a³/μ), v_c = √(μ/r), ε = −μ/(2a), h = √(μa) for a circle:
//   - LEO 400 km: a = 6778.137 km, T = 5553.6243 s (92.5604 min),
//     v_c = 7.668558 km/s, ε = −29.403392 km²/s², h = 51978.5379 km²/s.
//   - GEO: a = 42164 km, T = 86163.5706 s, v_c = 3.074666 km/s.
//   - a = 10000 km, e = 0.2: T = 9952.01 s, r_p = 8000 km, r_a = 12000 km,
//     v_p = 7.732404 km/s, v_a = 5.154936 km/s, ε = −19.9300 km²/s².
func TestPeriodAndCircularSpeedHandValues(t *testing.T) {
	tests := []struct {
		name       string
		a          float64
		wantPeriod float64
		wantSpeed  float64
		periodTol  float64
	}{
		{"LEO 400 km", EarthEquatorialRadiusKm + 400, 5553.6243, 7.668558, 0.01},
		{"LEO 300 km", EarthEquatorialRadiusKm + 300, 5431.1771, 7.725760, 0.01},
		{"GEO 42164 km", GeoSemiMajorAxisKm, 86163.5706, 3.074666, 0.01},
		{"a=10000 km", 10000, 9952.01, 0, 0.05},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			if got := Period(tc.a, MuEarth); math.Abs(got-tc.wantPeriod) > tc.periodTol {
				t.Fatalf("period: got %.4f s, want %.4f s", got, tc.wantPeriod)
			}
			if tc.wantSpeed != 0 {
				if got := CircularSpeed(tc.a, MuEarth); math.Abs(got-tc.wantSpeed) > 1e-6 {
					t.Fatalf("circular speed: got %.6f, want %.6f", got, tc.wantSpeed)
				}
			}
		})
	}
}

func TestGeoRadiusFromSiderealDay(t *testing.T) {
	// Inverting Kepler's third law for T = 86164.0905 s gives
	// a = (μ(T/2π)²)^(1/3) = 42164.1696 km, the unrounded GEO radius.
	a := math.Cbrt(MuEarth * math.Pow(SiderealDaySeconds/(2*math.Pi), 2))
	if math.Abs(a-42164.1696) > 0.01 {
		t.Fatalf("GEO radius from sidereal day: got %.4f km", a)
	}
	if got := Period(a, MuEarth); math.Abs(got-SiderealDaySeconds) > 1e-6 {
		t.Fatalf("period of derived radius: got %.6f", got)
	}
}

func TestEnergyAndAngularMomentumHandValues(t *testing.T) {
	a := EarthEquatorialRadiusKm + 400
	if got := SpecificEnergyFromA(a, MuEarth); math.Abs(got-(-29.403392)) > 1e-6 {
		t.Fatalf("LEO400 energy: got %.6f", got)
	}
	el := Elements{A: a}
	if got := el.AngularMomentumMagnitude(MuEarth); math.Abs(got-51978.5379) > 0.01 {
		t.Fatalf("LEO400 h: got %.4f", got)
	}
	// Same values from a state vector built by hand: r = (a,0,0),
	// v = (0, 7.668558, 0) km/s (circular speed above).
	s := State{R: vec.Vec3{X: a}, V: vec.Vec3{Y: 7.668558}}
	if got := SpecificEnergy(s, MuEarth); math.Abs(got-(-29.403392)) > 1e-4 {
		t.Fatalf("state energy: got %.6f", got)
	}
	if got := AngularMomentum(s).Norm(); math.Abs(got-51978.5379) > 0.05 {
		t.Fatalf("state h: got %.4f", got)
	}
}

func TestVisVivaApsisSpeeds(t *testing.T) {
	el := Elements{A: 10000, E: 0.2}
	if got := el.PeriapsisRadius(); got != 8000 {
		t.Fatalf("r_p: got %v", got)
	}
	if got := el.ApoapsisRadius(); got != 12000 {
		t.Fatalf("r_a: got %v", got)
	}
	vp, err := VisVivaSpeed(8000, 10000, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(vp-7.732404) > 1e-6 {
		t.Fatalf("v_p: got %.6f, want 7.732404", vp)
	}
	va, err := VisVivaSpeed(12000, 10000, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(va-5.154936) > 1e-6 {
		t.Fatalf("v_a: got %.6f, want 5.154936", va)
	}
	// Angular momentum conservation: r_p·v_p = r_a·v_a.
	if math.Abs(8000*vp-12000*va) > 1e-6 {
		t.Fatalf("h mismatch: %v vs %v", 8000*vp, 12000*va)
	}
	if _, err := VisVivaSpeed(25000, 10000, MuEarth); err == nil {
		t.Fatal("unreachable radius: want error, got nil")
	}
}

func TestMeanMotionConsistency(t *testing.T) {
	// n·T = 2π by definition.
	a := 26560.0
	if got := MeanMotion(a, MuEarth) * Period(a, MuEarth); math.Abs(got-2*math.Pi) > 1e-12 {
		t.Fatalf("n*T: got %v", got)
	}
}

func TestValidate(t *testing.T) {
	good := Elements{A: 7000, E: 0.1, I: 0.5}
	if err := good.Validate(); err != nil {
		t.Fatal(err)
	}
	for _, bad := range []Elements{
		{A: 0, E: 0.1},
		{A: -5, E: 0.1},
		{A: 7000, E: 1},
		{A: 7000, E: -0.1},
		{A: 7000, E: 0.1, I: -0.1},
		{A: 7000, E: 0.1, I: math.Pi + 0.1},
	} {
		if err := bad.Validate(); err == nil {
			t.Fatalf("elements %+v: want error, got nil", bad)
		}
	}
}
