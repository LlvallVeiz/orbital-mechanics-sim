package report

import (
	"math"
	"strings"
	"testing"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/propagate"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/transfer"
)

func TestElementsReportContainsHandValues(t *testing.T) {
	el := orbit.Elements{A: 6778.137, E: 0.001, I: 51.6 * math.Pi / 180, RAAN: 40 * math.Pi / 180, ArgP: 90 * math.Pi / 180}
	s, err := orbit.ElementsToState(el, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	out := ElementsReport(el, s)
	// Period of a=6778.137 km is 5553.6243 s (docs/VALIDATION.md).
	for _, want := range []string{"a_km        = 6778.137", "period_s    = 5553.6243", "period_min  = 92.5604", "i_deg       = 51.600000"} {
		if !strings.Contains(out, want) {
			t.Fatalf("report missing %q:\n%s", want, out)
		}
	}
	if !strings.HasSuffix(out, "\n") {
		t.Fatal("report must end with newline")
	}
}

func TestStateReportRoundTrip(t *testing.T) {
	s, err := orbit.ElementsToState(orbit.Elements{A: 10000, E: 0.2}, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	el, err := orbit.StateToElements(s, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	out := StateReport(s, el)
	if !strings.Contains(out, "r_km        = (8000.000000, 0.000000, 0.000000)") {
		t.Fatalf("state report:\n%s", out)
	}
}

func TestHohmannReportHandValues(t *testing.T) {
	h, err := transfer.Hohmann(orbit.EarthEquatorialRadiusKm+300, orbit.GeoSemiMajorAxisKm, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	out := HohmannReport(h)
	for _, want := range []string{"dv1_km_s = 2.425730", "dv2_km_s = 1.466824", "dv_total_km_s = 3.892554", "tof_h = 5.2750"} {
		if !strings.Contains(out, want) {
			t.Fatalf("report missing %q:\n%s", want, out)
		}
	}
}

func TestComparisonReport(t *testing.T) {
	c, err := transfer.Compare(orbit.EarthEquatorialRadiusKm+300, orbit.GeoSemiMajorAxisKm, 80000, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	out := ComparisonReport(c)
	for _, want := range []string{"cheaper = hohmann", "radius_ratio = 6.3137", "dv_total_km_s = 4.193184"} {
		if !strings.Contains(out, want) {
			t.Fatalf("report missing %q:\n%s", want, out)
		}
	}
}

func TestPropagateReport(t *testing.T) {
	s, err := orbit.ElementsToState(orbit.Elements{A: 10000, E: 0.2, I: 30 * math.Pi / 180}, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	c, err := propagate.Compare(s, 100, 5, orbit.MuEarth)
	if err != nil {
		t.Fatal(err)
	}
	out := PropagateReport(100, c)
	for _, want := range []string{"dt_s = 100.000", "rk4_steps = 20", "position_diff_km ="} {
		if !strings.Contains(out, want) {
			t.Fatalf("report missing %q:\n%s", want, out)
		}
	}
}
