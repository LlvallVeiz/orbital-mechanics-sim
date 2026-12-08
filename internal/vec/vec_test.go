package vec

import (
	"math"
	"testing"
)

func close(t *testing.T, name string, got, want, tol float64) {
	t.Helper()
	if math.Abs(got-want) > tol {
		t.Fatalf("%s: got %.12g, want %.12g (tol %g)", name, got, want, tol)
	}
}

func TestAddSubScale(t *testing.T) {
	a := Vec3{1, 2, 3}
	b := Vec3{4, -5, 6}
	if got := a.Add(b); got != (Vec3{5, -3, 9}) {
		t.Fatalf("Add: got %v", got)
	}
	if got := a.Sub(b); got != (Vec3{-3, 7, -3}) {
		t.Fatalf("Sub: got %v", got)
	}
	if got := a.Scale(2.5); got != (Vec3{2.5, 5, 7.5}) {
		t.Fatalf("Scale: got %v", got)
	}
}

func TestDotCrossNorm(t *testing.T) {
	// Hand values: (1,2,3)·(4,-5,6) = 4-10+18 = 12.
	// (1,2,3)×(4,-5,6) = (2*6-3*(-5), 3*4-1*6, 1*(-5)-2*4) = (27, 6, -13).
	a := Vec3{1, 2, 3}
	b := Vec3{4, -5, 6}
	close(t, "Dot", a.Dot(b), 12, 1e-12)
	if got := a.Cross(b); got != (Vec3{27, 6, -13}) {
		t.Fatalf("Cross: got %v", got)
	}
	// |(3,4,0)| = 5 by Pythagoras.
	close(t, "Norm", Vec3{3, 4, 0}.Norm(), 5, 1e-12)
	close(t, "NormSq", Vec3{3, 4, 0}.NormSq(), 25, 1e-12)
}

func TestCrossOrthogonality(t *testing.T) {
	a := Vec3{2, -1, 0.5}
	b := Vec3{-3, 4, 2}
	c := a.Cross(b)
	close(t, "c·a", c.Dot(a), 0, 1e-12)
	close(t, "c·b", c.Dot(b), 0, 1e-12)
	// Antisymmetry: a×b = -(b×a).
	if c != b.Cross(a).Scale(-1) {
		t.Fatalf("cross product not antisymmetric: %v vs %v", c, b.Cross(a))
	}
}

func TestUnit(t *testing.T) {
	u, err := Vec3{3, 4, 0}.Unit()
	if err != nil {
		t.Fatal(err)
	}
	close(t, "unit norm", u.Norm(), 1, 1e-12)
	close(t, "unit x", u.X, 0.6, 1e-12)
	close(t, "unit y", u.Y, 0.8, 1e-12)
	if _, err := (Vec3{}).Unit(); err == nil {
		t.Fatal("Unit of zero vector: want error, got nil")
	}
}

func TestAngleBetween(t *testing.T) {
	tests := []struct {
		name string
		a, b Vec3
		want float64
	}{
		{"parallel", Vec3{1, 0, 0}, Vec3{5, 0, 0}, 0},
		{"perpendicular", Vec3{1, 0, 0}, Vec3{0, 1, 0}, math.Pi / 2},
		{"opposite", Vec3{1, 0, 0}, Vec3{-1, 0, 0}, math.Pi},
		{"45deg", Vec3{1, 0, 0}, Vec3{1, 1, 0}, math.Pi / 4},
	}
	for _, tc := range tests {
		t.Run(tc.name, func(t *testing.T) {
			got, err := AngleBetween(tc.a, tc.b)
			if err != nil {
				t.Fatal(err)
			}
			close(t, "angle", got, tc.want, 1e-12)
		})
	}
	if _, err := AngleBetween(Vec3{}, Vec3{1, 0, 0}); err == nil {
		t.Fatal("angle with zero vector: want error, got nil")
	}
}

func TestString(t *testing.T) {
	if got := (Vec3{1, -2.5, 3}).String(); got != "(1.000000, -2.500000, 3.000000)" {
		t.Fatalf("String: got %q", got)
	}
}
