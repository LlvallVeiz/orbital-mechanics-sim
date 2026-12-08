package orbit

import (
	"math"
	"testing"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/kepler"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

func deg(d float64) float64 { return d * math.Pi / 180 }

func stateDiff(a, b State) (float64, float64) {
	return a.R.Sub(b.R).Norm(), a.V.Sub(b.V).Norm()
}

func TestElementsToStateHandValues(t *testing.T) {
	// Equatorial a=10000, e=0.2 at periapsis: r=(8000,0,0),
	// v=(0, v_p, 0) with v_p=7.732404 km/s (docs/VALIDATION.md).
	s, err := ElementsToState(Elements{A: 10000, E: 0.2}, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if dr, dv := stateDiff(s, State{R: vec.Vec3{X: 8000}, V: vec.Vec3{Y: 7.732404}}); dr > 1e-9 || dv > 1e-6 {
		t.Fatalf("periapsis state: got r=%v v=%v", s.R, s.V)
	}
	// At apoapsis: r=(-12000,0,0), v=(0,-5.154936,0).
	s, err = ElementsToState(Elements{A: 10000, E: 0.2, Nu: math.Pi}, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if dr, dv := stateDiff(s, State{R: vec.Vec3{X: -12000}, V: vec.Vec3{Y: -5.154936}}); dr > 1e-9 || dv > 1e-6 {
		t.Fatalf("apoapsis state: got r=%v v=%v", s.R, s.V)
	}
	// Polar circular orbit, ν=90°: position on +z axis, velocity along -x
	// with circular speed 7.668558 km/s at a=6778.137 km.
	s, err = ElementsToState(Elements{A: 6778.137, I: math.Pi / 2, Nu: math.Pi / 2}, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	want := State{R: vec.Vec3{Z: 6778.137}, V: vec.Vec3{X: -7.668558}}
	if dr, dv := stateDiff(s, want); dr > 1e-9 || dv > 1e-6 {
		t.Fatalf("polar state: got r=%v v=%v", s.R, s.V)
	}
}

func TestStateToElementsHandValues(t *testing.T) {
	// Hand state: circular equatorial LEO 400 km.
	s := State{R: vec.Vec3{X: 6778.137}, V: vec.Vec3{Y: 7.668558}}
	el, err := StateToElements(s, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(el.A-6778.137) > 0.01 || el.E > 1e-6 || el.I > 1e-9 {
		t.Fatalf("elements: got %+v", el)
	}
	// Hand state: periapsis of the a=10000, e=0.2 equatorial orbit.
	s = State{R: vec.Vec3{X: 8000}, V: vec.Vec3{Y: 7.732404}}
	el, err = StateToElements(s, MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(el.A-10000) > 0.01 || math.Abs(el.E-0.2) > 1e-6 {
		t.Fatalf("elements: got %+v", el)
	}
	if d := math.Abs(kepler.NormalizeAngle(el.Nu)); d > 1e-6 && math.Abs(d-2*math.Pi) > 1e-6 {
		t.Fatalf("nu at periapsis: got %v", el.Nu)
	}
}

func TestRoundTripElementsStateElements(t *testing.T) {
	cases := []Elements{
		{A: 6778.137, E: 0.001, I: deg(51.6), RAAN: deg(40), ArgP: deg(90), Nu: deg(10)},
		{A: 10000, E: 0.2, I: deg(30), RAAN: deg(80), ArgP: deg(45), Nu: deg(120)},
		{A: 26560, E: 0.72, I: deg(63.4), RAAN: deg(200), ArgP: deg(270), Nu: deg(350)},
		{A: 42164, E: 0.0002, I: deg(0.05), RAAN: deg(10), ArgP: deg(20), Nu: deg(200)},
		{A: 8000, E: 0.5, I: deg(120), RAAN: deg(310), ArgP: deg(15), Nu: deg(270)},
		{A: 20000, E: 0.9, I: deg(10), RAAN: deg(0), ArgP: deg(0), Nu: deg(5)},
	}
	for _, want := range cases {
		s, err := ElementsToState(want, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		got, err := StateToElements(s, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		if math.Abs(got.A-want.A) > 1e-6 || math.Abs(got.E-want.E) > 1e-9 || math.Abs(got.I-want.I) > 1e-9 {
			t.Fatalf("a/e/i mismatch: got %+v want %+v", got, want)
		}
		for _, pair := range [][2]float64{{got.RAAN, want.RAAN}, {got.ArgP, want.ArgP}, {got.Nu, want.Nu}} {
			d := math.Abs(kepler.NormalizeAngle(pair[0] - pair[1]))
			if d > 1e-9 && math.Abs(d-2*math.Pi) > 1e-9 {
				t.Fatalf("angle mismatch: got %+v want %+v", got, want)
			}
		}
		// And the state must survive a second conversion.
		s2, err := ElementsToState(got, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		if dr, dv := stateDiff(s, s2); dr > 1e-6 || dv > 1e-9 {
			t.Fatalf("state round trip: dr=%g km dv=%g km/s", dr, dv)
		}
	}
}

func TestRoundTripSingularCases(t *testing.T) {
	// Circular equatorial, circular inclined, and eccentric equatorial
	// orbits have undefined classical angles; the state vector must
	// still round-trip exactly.
	cases := []Elements{
		{A: 6778.137, E: 0, I: 0, Nu: deg(75)},
		{A: 7178.137, E: 0, I: deg(98.6), RAAN: deg(120), Nu: deg(200)},
		{A: 10000, E: 0.3, I: 0, ArgP: deg(60), Nu: deg(140)},
	}
	for _, want := range cases {
		s, err := ElementsToState(want, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		el, err := StateToElements(s, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		s2, err := ElementsToState(el, MuEarth)
		if err != nil {
			t.Fatal(err)
		}
		if dr, dv := stateDiff(s, s2); dr > 1e-6 || dv > 1e-9 {
			t.Fatalf("singular round trip %+v: dr=%g dv=%g (elements %+v)", want, dr, dv, el)
		}
	}
}

func TestStateToElementsRejectsUnbound(t *testing.T) {
	// Escape speed at 6778.137 km is √2·7.668558 ≈ 10.846 km/s; 12 km/s
	// is hyperbolic and must be rejected.
	s := State{R: vec.Vec3{X: 6778.137}, V: vec.Vec3{Y: 12}}
	if _, err := StateToElements(s, MuEarth); err == nil {
		t.Fatal("hyperbolic state: want error, got nil")
	}
	if _, err := StateToElements(State{}, MuEarth); err == nil {
		t.Fatal("zero state: want error, got nil")
	}
}

func TestElementsToStateRejectsBadInput(t *testing.T) {
	if _, err := ElementsToState(Elements{A: 7000, E: 1.2}, MuEarth); err == nil {
		t.Fatal("e>1: want error, got nil")
	}
	if _, err := ElementsToState(Elements{A: 7000}, -1); err == nil {
		t.Fatal("mu<0: want error, got nil")
	}
}
