// Package report formats orbital-mechanics results as plain text for
// the CLI. Every formatter returns a string ending with a newline so
// outputs can be diffed and pasted into documentation verbatim.
package report

import (
	"fmt"
	"math"
	"strings"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/propagate"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/transfer"
)

func deg(rad float64) float64 { return rad * 180 / math.Pi }

// Elements formats Keplerian elements with angles in degrees.
func Elements(el orbit.Elements) string {
	var b strings.Builder
	fmt.Fprintf(&b, "a_km        = %.3f\n", el.A)
	fmt.Fprintf(&b, "e           = %.6f\n", el.E)
	fmt.Fprintf(&b, "i_deg       = %.6f\n", deg(el.I))
	fmt.Fprintf(&b, "raan_deg    = %.6f\n", deg(el.RAAN))
	fmt.Fprintf(&b, "argp_deg    = %.6f\n", deg(el.ArgP))
	fmt.Fprintf(&b, "nu_deg      = %.6f\n", deg(el.Nu))
	return b.String()
}

// State formats a state vector plus its radius and speed.
func State(s orbit.State) string {
	var b strings.Builder
	fmt.Fprintf(&b, "r_km        = %s\n", s.R.String())
	fmt.Fprintf(&b, "v_km_s      = %s\n", s.V.String())
	fmt.Fprintf(&b, "|r|_km      = %.3f\n", s.R.Norm())
	fmt.Fprintf(&b, "|v|_km_s    = %.6f\n", s.V.Norm())
	return b.String()
}

// Derived formats period, apsides, energy, and angular momentum for an
// orbit around Earth.
func Derived(el orbit.Elements) string {
	period := orbit.Period(el.A, orbit.MuEarth)
	var b strings.Builder
	fmt.Fprintf(&b, "period_s    = %.4f\n", period)
	fmt.Fprintf(&b, "period_min  = %.4f\n", period/60)
	fmt.Fprintf(&b, "periapsis_km = %.3f (alt %.3f km)\n", el.PeriapsisRadius(), el.PeriapsisRadius()-orbit.EarthEquatorialRadiusKm)
	fmt.Fprintf(&b, "apoapsis_km  = %.3f (alt %.3f km)\n", el.ApoapsisRadius(), el.ApoapsisRadius()-orbit.EarthEquatorialRadiusKm)
	fmt.Fprintf(&b, "energy_km2_s2 = %.6f\n", orbit.SpecificEnergyFromA(el.A, orbit.MuEarth))
	fmt.Fprintf(&b, "angmom_km2_s  = %.4f\n", el.AngularMomentumMagnitude(orbit.MuEarth))
	return b.String()
}

// ElementsReport is the full `elements` subcommand output.
func ElementsReport(el orbit.Elements, s orbit.State) string {
	return "elements:\n" + indent(Elements(el)) + "state:\n" + indent(State(s)) + "derived:\n" + indent(Derived(el))
}

// StateReport is the full `state` subcommand output.
func StateReport(s orbit.State, el orbit.Elements) string {
	return "state:\n" + indent(State(s)) + "elements:\n" + indent(Elements(el)) + "derived:\n" + indent(Derived(el))
}

// PropagateReport formats a propagation comparison.
func PropagateReport(dt float64, c propagate.Comparison) string {
	var b strings.Builder
	fmt.Fprintf(&b, "dt_s = %.3f\n", dt)
	b.WriteString("analytic:\n")
	b.WriteString(indent(State(c.Analytic)))
	b.WriteString("rk4:\n")
	b.WriteString(indent(State(c.Numeric)))
	fmt.Fprintf(&b, "rk4_steps = %d\n", c.Steps)
	fmt.Fprintf(&b, "position_diff_km = %.9f\n", c.PositionDiffKm)
	fmt.Fprintf(&b, "velocity_diff_km_s = %.12f\n", c.VelocityDiff)
	fmt.Fprintf(&b, "energy_drift_km2_s2 = %.12f\n", c.EnergyDrift)
	fmt.Fprintf(&b, "angmom_drift_km2_s = %.9f\n", c.AngMomDrift)
	return b.String()
}

// HohmannReport formats a Hohmann transfer result.
func HohmannReport(h transfer.HohmannResult) string {
	var b strings.Builder
	fmt.Fprintf(&b, "r1_km = %.3f\n", h.R1)
	fmt.Fprintf(&b, "r2_km = %.3f\n", h.R2)
	fmt.Fprintf(&b, "transfer_a_km = %.4f\n", h.A)
	fmt.Fprintf(&b, "transfer_e = %.6f\n", h.E)
	fmt.Fprintf(&b, "v_circ1_km_s = %.6f\n", h.VCirc1)
	fmt.Fprintf(&b, "v_trans1_km_s = %.6f\n", h.VTrans1)
	fmt.Fprintf(&b, "dv1_km_s = %.6f\n", h.Dv1)
	fmt.Fprintf(&b, "v_trans2_km_s = %.6f\n", h.VTrans2)
	fmt.Fprintf(&b, "v_circ2_km_s = %.6f\n", h.VCirc2)
	fmt.Fprintf(&b, "dv2_km_s = %.6f\n", h.Dv2)
	fmt.Fprintf(&b, "dv_total_km_s = %.6f\n", h.Total)
	fmt.Fprintf(&b, "tof_s = %.2f\n", h.TOF)
	fmt.Fprintf(&b, "tof_h = %.4f\n", h.TOF/3600)
	return b.String()
}

// ComparisonReport formats a Hohmann vs bi-elliptic comparison.
func ComparisonReport(c transfer.Comparison) string {
	var b strings.Builder
	b.WriteString("hohmann:\n")
	b.WriteString(indent(HohmannReport(c.Hohmann)))
	b.WriteString("bi-elliptic:\n")
	fmt.Fprintf(&b, "  rb_km = %.3f\n", c.BiElliptic.Rb)
	fmt.Fprintf(&b, "  a1_km = %.4f\n", c.BiElliptic.A1)
	fmt.Fprintf(&b, "  a2_km = %.4f\n", c.BiElliptic.A2)
	fmt.Fprintf(&b, "  dv1_km_s = %.6f\n", c.BiElliptic.Dv1)
	fmt.Fprintf(&b, "  dv2_km_s = %.6f\n", c.BiElliptic.Dv2)
	fmt.Fprintf(&b, "  dv3_km_s = %.6f\n", c.BiElliptic.Dv3)
	fmt.Fprintf(&b, "  dv_total_km_s = %.6f\n", c.BiElliptic.Total)
	fmt.Fprintf(&b, "  tof_h = %.4f\n", c.BiElliptic.TOF/3600)
	fmt.Fprintf(&b, "radius_ratio = %.4f\n", c.Ratio)
	fmt.Fprintf(&b, "cheaper = %s\n", c.Cheaper)
	fmt.Fprintf(&b, "saving_km_s = %.6f\n", c.SavingKmS)
	return b.String()
}

func indent(s string) string {
	lines := strings.Split(strings.TrimSuffix(s, "\n"), "\n")
	for i := range lines {
		lines[i] = "  " + lines[i]
	}
	return strings.Join(lines, "\n") + "\n"
}
