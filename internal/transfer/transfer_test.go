package transfer

import (
	"math"
	"testing"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
)

// Hand-computed LEO 300 km → GEO reference (docs/VALIDATION.md):
// r1 = 6678.137 km, r2 = 42164 km, a_t = 24421.0685 km.
//
//	Δv1 = √(μ(2/r1−1/a_t)) − √(μ/r1) = 2.425730 km/s
//	Δv2 = √(μ/r2) − √(μ(2/r2−1/a_t)) = 1.466824 km/s
//	total = 3.892554 km/s, TOF = π√(a_t³/μ) = 18990.13 s (5.2750 h).
func TestHohmannLeoToGeoHandValues(t *testing.T) {
	r1 := orbit.EarthEquatorialRadiusKm + 300
	res, err := Hohmann(r1, orbit.GeoSemiMajorAxisKm, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(res.A-24421.0685) > 1e-4 {
		t.Fatalf("a_t: got %.4f", res.A)
	}
	if math.Abs(res.Dv1-2.425730) > 1e-6 {
		t.Fatalf("dv1: got %.6f, want 2.425730", res.Dv1)
	}
	if math.Abs(res.Dv2-1.466824) > 1e-6 {
		t.Fatalf("dv2: got %.6f, want 1.466824", res.Dv2)
	}
	if math.Abs(res.Total-3.892554) > 1e-6 {
		t.Fatalf("total: got %.6f, want 3.892554", res.Total)
	}
	if math.Abs(res.TOF-18990.13) > 0.05 {
		t.Fatalf("TOF: got %.2f s, want 18990.13 s", res.TOF)
	}
	// Eccentricity of the transfer ellipse: (r2-r1)/(r1+r2).
	wantE := (42164 - r1) / (42164 + r1)
	if math.Abs(res.E-wantE) > 1e-12 {
		t.Fatalf("e: got %v want %v", res.E, wantE)
	}
}

func TestHohmannInwardIsSymmetric(t *testing.T) {
	// GEO → LEO 300 km: burns are retrograde (negative) with the same
	// magnitudes swapped, and the same total and flight time.
	r1 := orbit.EarthEquatorialRadiusKm + 300
	out, err := Hohmann(r1, orbit.GeoSemiMajorAxisKm, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	in, err := Hohmann(orbit.GeoSemiMajorAxisKm, r1, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if in.Dv1 >= 0 || in.Dv2 >= 0 {
		t.Fatalf("inward burns should be negative: %v %v", in.Dv1, in.Dv2)
	}
	if math.Abs(in.Total-out.Total) > 1e-9 || math.Abs(in.TOF-out.TOF) > 1e-9 {
		t.Fatalf("asymmetry: in total %v TOF %v; out total %v TOF %v", in.Total, in.TOF, out.Total, out.TOF)
	}
	if math.Abs(math.Abs(in.Dv1)-out.Dv2) > 1e-9 || math.Abs(math.Abs(in.Dv2)-out.Dv1) > 1e-9 {
		t.Fatalf("burn magnitudes not swapped: in %v %v out %v %v", in.Dv1, in.Dv2, out.Dv1, out.Dv2)
	}
}

func TestHohmannSameOrbitIsZero(t *testing.T) {
	res, err := Hohmann(7000, 7000, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if res.Total > 1e-12 || res.E != 0 {
		t.Fatalf("same-orbit transfer: %+v", res)
	}
	if math.Abs(res.TOF-orbit.Period(7000, orbit.MuEarth)/2) > 1e-9 {
		t.Fatalf("TOF: got %v", res.TOF)
	}
}

func TestBiEllipticDegeneratesToHohmann(t *testing.T) {
	// rb = r2: the second ellipse is the target circle, Dv3 = 0, and
	// the total equals the Hohmann total.
	r1 := orbit.EarthEquatorialRadiusKm + 300
	b, err := BiElliptic(r1, orbit.GeoSemiMajorAxisKm, orbit.GeoSemiMajorAxisKm, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	h, err := Hohmann(r1, orbit.GeoSemiMajorAxisKm, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(b.Dv3) > 1e-12 || math.Abs(b.Total-h.Total) > 1e-9 {
		t.Fatalf("degenerate bi-elliptic: %+v vs Hohmann total %v", b, h.Total)
	}
}

func TestBiEllipticLeoGeoLoses(t *testing.T) {
	// Hand values for rb = 80000 km (docs/VALIDATION.md): burns
	// 2.770786, 0.978331, -0.444067 km/s; total 4.193184 km/s.
	// Ratio r2/r1 ≈ 6.31 < 11.94, so Hohmann must win.
	r1 := orbit.EarthEquatorialRadiusKm + 300
	c, err := Compare(r1, orbit.GeoSemiMajorAxisKm, 80000, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(c.BiElliptic.Total-4.193184) > 1e-6 {
		t.Fatalf("bi-elliptic total: got %.6f, want 4.193184", c.BiElliptic.Total)
	}
	if c.Cheaper != "hohmann" {
		t.Fatalf("cheaper: got %q, want hohmann", c.Cheaper)
	}
	if math.Abs(c.Ratio-6.3137) > 1e-3 {
		t.Fatalf("ratio: got %v", c.Ratio)
	}
	if c.BiElliptic.TOF <= c.Hohmann.TOF {
		t.Fatalf("bi-elliptic TOF %v should exceed Hohmann %v", c.BiElliptic.TOF, c.Hohmann.TOF)
	}
}

func TestBiEllipticWinsAtLargeRatio(t *testing.T) {
	// Ratio 20 (> 15.58) with rb = 2·r2: the bi-elliptic transfer is
	// cheaper than Hohmann (threshold theory in docs/RESEARCH.md).
	r1 := 7000.0
	r2 := 20 * r1
	c, err := Compare(r1, r2, 2*r2, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	if c.Cheaper != "bi-elliptic" {
		t.Fatalf("ratio 20: cheaper=%q (Hohmann %.6f, bi-elliptic %.6f)", c.Cheaper, c.Hohmann.Total, c.BiElliptic.Total)
	}
	if c.SavingKmS <= 0 {
		t.Fatalf("saving: got %v", c.SavingKmS)
	}
}

func TestTransferErrors(t *testing.T) {
	if _, err := Hohmann(0, 7000, orbit.MuEarth); err == nil {
		t.Fatal("r1=0: want error, got nil")
	}
	if _, err := BiElliptic(7000, 42164, 20000, orbit.MuEarth); err == nil {
		t.Fatal("rb below target: want error, got nil")
	}
	if _, err := Compare(7000, 42164, 80000, -1); err == nil {
		t.Fatal("mu<0: want error, got nil")
	}
}
