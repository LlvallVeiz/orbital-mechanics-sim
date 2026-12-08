// Command orbital-mechanics-sim is a two-body orbital mechanics tool:
// Keplerian element / state-vector conversion, analytic and RK4
// propagation, Hohmann and bi-elliptic transfers, validation against
// hand-computed reference values, and batch summaries of orbit lists.
//
// Units: kilometres, seconds, km/s. Angles on the command line are in
// degrees. See README.md and docs/VALIDATION.md.
package main

import (
	"flag"
	"fmt"
	"io"
	"math"
	"os"
	"strings"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/batch"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/kepler"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/propagate"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/report"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/transfer"
	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/vec"
)

const usage = `orbital-mechanics-sim — two-body orbital mechanics (km, s, km/s; angles in degrees)

usage: orbital-mechanics-sim <subcommand> [flags]

subcommands:
  elements    elements -> state vector + derived quantities
  state       state vector -> elements + derived quantities
  propagate   propagate an orbit by -dt seconds (analytic, rk4, or both)
  hohmann     Hohmann transfer between circular orbits (optional bi-elliptic comparison)
  validate    check results against hand-computed reference values
  batch       summarize a CSV/JSON list of orbits

element flags (elements, propagate): -a -e -i -raan -argp -nu
run "orbital-mechanics-sim <subcommand> -h" for subcommand flags.
`

func main() {
	if err := run(os.Args[1:], os.Stdout); err != nil {
		fmt.Fprintln(os.Stderr, "error:", err)
		os.Exit(1)
	}
}

func run(args []string, stdout io.Writer) error {
	if len(args) == 0 {
		fmt.Fprint(stdout, usage)
		return nil
	}
	switch args[0] {
	case "elements":
		return cmdElements(args[1:], stdout)
	case "state":
		return cmdState(args[1:], stdout)
	case "propagate":
		return cmdPropagate(args[1:], stdout)
	case "hohmann":
		return cmdHohmann(args[1:], stdout)
	case "validate":
		return cmdValidate(stdout)
	case "batch":
		return cmdBatch(args[1:], stdout)
	case "help", "-h", "--help":
		fmt.Fprint(stdout, usage)
		return nil
	default:
		return fmt.Errorf("unknown subcommand %q\n%s", args[0], usage)
	}
}

// elementFlags registers the shared Keplerian element flags and returns
// a function building Elements from their values.
func elementFlags(fs *flag.FlagSet) func() orbit.Elements {
	a := fs.Float64("a", 6778.137, "semi-major axis, km")
	e := fs.Float64("e", 0, "eccentricity [0,1)")
	i := fs.Float64("i", 0, "inclination, deg")
	raan := fs.Float64("raan", 0, "right ascension of ascending node, deg")
	argp := fs.Float64("argp", 0, "argument of periapsis, deg")
	nu := fs.Float64("nu", 0, "true anomaly, deg")
	return func() orbit.Elements {
		d := math.Pi / 180
		return orbit.Elements{A: *a, E: *e, I: *i * d, RAAN: *raan * d, ArgP: *argp * d, Nu: *nu * d}
	}
}

func cmdElements(args []string, stdout io.Writer) error {
	fs := flag.NewFlagSet("elements", flag.ContinueOnError)
	build := elementFlags(fs)
	if err := fs.Parse(args); err != nil {
		return err
	}
	el := build()
	s, err := orbit.ElementsToState(el, orbit.MuEarth)
	if err != nil {
		return err
	}
	fmt.Fprint(stdout, report.ElementsReport(el, s))
	return nil
}

func cmdState(args []string, stdout io.Writer) error {
	fs := flag.NewFlagSet("state", flag.ContinueOnError)
	rx := fs.Float64("rx", 6778.137, "position x, km")
	ry := fs.Float64("ry", 0, "position y, km")
	rz := fs.Float64("rz", 0, "position z, km")
	vx := fs.Float64("vx", 0, "velocity x, km/s")
	vy := fs.Float64("vy", 7.668558, "velocity y, km/s")
	vz := fs.Float64("vz", 0, "velocity z, km/s")
	if err := fs.Parse(args); err != nil {
		return err
	}
	s := orbit.State{R: vec.Vec3{X: *rx, Y: *ry, Z: *rz}, V: vec.Vec3{X: *vx, Y: *vy, Z: *vz}}
	el, err := orbit.StateToElements(s, orbit.MuEarth)
	if err != nil {
		return err
	}
	fmt.Fprint(stdout, report.StateReport(s, el))
	return nil
}

func cmdPropagate(args []string, stdout io.Writer) error {
	fs := flag.NewFlagSet("propagate", flag.ContinueOnError)
	build := elementFlags(fs)
	dt := fs.Float64("dt", 3600, "propagation interval, s (may be negative)")
	method := fs.String("method", "both", "analytic, rk4, or both")
	step := fs.Float64("step", 10, "RK4 step size, s")
	if err := fs.Parse(args); err != nil {
		return err
	}
	el := build()
	s, err := orbit.ElementsToState(el, orbit.MuEarth)
	if err != nil {
		return err
	}
	switch *method {
	case "analytic":
		out, err := propagate.Analytic(s, *dt, orbit.MuEarth)
		if err != nil {
			return err
		}
		fmt.Fprintf(stdout, "dt_s = %.3f\nmethod = analytic\n", *dt)
		fmt.Fprint(stdout, report.State(out))
	case "rk4":
		out, steps, err := propagate.RK4(s, *dt, *step, orbit.MuEarth)
		if err != nil {
			return err
		}
		fmt.Fprintf(stdout, "dt_s = %.3f\nmethod = rk4\nrk4_steps = %d\n", *dt, steps)
		fmt.Fprint(stdout, report.State(out))
	case "both":
		c, err := propagate.Compare(s, *dt, *step, orbit.MuEarth)
		if err != nil {
			return err
		}
		fmt.Fprint(stdout, report.PropagateReport(*dt, c))
	default:
		return fmt.Errorf("unknown method %q (want analytic, rk4, or both)", *method)
	}
	return nil
}

func cmdHohmann(args []string, stdout io.Writer) error {
	fs := flag.NewFlagSet("hohmann", flag.ContinueOnError)
	r1 := fs.Float64("r1", 0, "initial circular radius, km")
	r2 := fs.Float64("r2", 0, "target circular radius, km")
	r1Alt := fs.Float64("r1-alt", -1, "initial altitude above equatorial radius, km (overrides -r1 when >= 0)")
	r2Alt := fs.Float64("r2-alt", -1, "target altitude above equatorial radius, km (overrides -r2 when >= 0)")
	rb := fs.Float64("rb", 0, "bi-elliptic intermediate radius, km (0 = Hohmann only)")
	if err := fs.Parse(args); err != nil {
		return err
	}
	rad1, rad2 := *r1, *r2
	if *r1Alt >= 0 {
		rad1 = orbit.EarthEquatorialRadiusKm + *r1Alt
	}
	if *r2Alt >= 0 {
		rad2 = orbit.EarthEquatorialRadiusKm + *r2Alt
	}
	if rad1 <= 0 || rad2 <= 0 {
		return fmt.Errorf("specify -r1/-r2 or -r1-alt/-r2-alt with positive radii")
	}
	if *rb > 0 {
		c, err := transfer.Compare(rad1, rad2, *rb, orbit.MuEarth)
		if err != nil {
			return err
		}
		fmt.Fprint(stdout, report.ComparisonReport(c))
		return nil
	}
	h, err := transfer.Hohmann(rad1, rad2, orbit.MuEarth)
	if err != nil {
		return err
	}
	fmt.Fprint(stdout, report.HohmannReport(h))
	return nil
}

func cmdBatch(args []string, stdout io.Writer) error {
	fs := flag.NewFlagSet("batch", flag.ContinueOnError)
	in := fs.String("in", "", "input CSV or JSON file")
	out := fs.String("out", "", "output file (default: stdout)")
	format := fs.String("format", "", "output format: csv or json (default: from -out extension, else csv)")
	if err := fs.Parse(args); err != nil {
		return err
	}
	if *in == "" {
		return fmt.Errorf("batch requires -in <file>")
	}
	f, err := os.Open(*in)
	if err != nil {
		return err
	}
	defer f.Close()
	var inputs []batch.OrbitInput
	if strings.HasSuffix(strings.ToLower(*in), ".json") {
		inputs, err = batch.ReadJSON(f)
	} else {
		inputs, err = batch.ReadCSV(f)
	}
	if err != nil {
		return err
	}
	summaries, err := batch.SummarizeAll(inputs)
	if err != nil {
		return err
	}
	w := stdout
	if *out != "" {
		of, err := os.Create(*out)
		if err != nil {
			return err
		}
		defer of.Close()
		w = of
	}
	outFormat := *format
	if outFormat == "" {
		if strings.HasSuffix(strings.ToLower(*out), ".json") {
			outFormat = "json"
		} else {
			outFormat = "csv"
		}
	}
	switch outFormat {
	case "csv":
		return batch.WriteCSV(w, summaries)
	case "json":
		return batch.WriteJSON(w, summaries)
	default:
		return fmt.Errorf("unknown format %q (want csv or json)", outFormat)
	}
}

// validationCheck is one hand-computed reference comparison.
type validationCheck struct {
	name string
	got  float64
	want float64
	tol  float64
	unit string
}

func cmdValidate(stdout io.Writer) error {
	checks, err := validationChecks()
	if err != nil {
		return err
	}
	failed := 0
	for _, c := range checks {
		status := "PASS"
		if math.Abs(c.got-c.want) > c.tol {
			status = "FAIL"
			failed++
		}
		fmt.Fprintf(stdout, "%s %-42s got=%.6f want=%.6f tol=%g %s\n", status, c.name, c.got, c.want, c.tol, c.unit)
	}
	fmt.Fprintf(stdout, "%d/%d checks passed\n", len(checks)-failed, len(checks))
	if failed > 0 {
		return fmt.Errorf("%d validation checks failed", failed)
	}
	return nil
}

// validationChecks compares library results with values computed by
// hand from the formulas in docs/VALIDATION.md.
func validationChecks() ([]validationCheck, error) {
	mu := orbit.MuEarth
	leoA := orbit.EarthEquatorialRadiusKm + 400
	h, err := transfer.Hohmann(orbit.EarthEquatorialRadiusKm+300, orbit.GeoSemiMajorAxisKm, mu)
	if err != nil {
		return nil, err
	}
	E, _, err := kepler.SolveKepler(0.1, 0.9)
	if err != nil {
		return nil, err
	}
	// Round trip and RK4 conservation on the eccentric test orbit.
	el := orbit.Elements{A: 10000, E: 0.2, I: 30 * math.Pi / 180, RAAN: 80 * math.Pi / 180, ArgP: 45 * math.Pi / 180, Nu: 120 * math.Pi / 180}
	s, err := orbit.ElementsToState(el, mu)
	if err != nil {
		return nil, err
	}
	el2, err := orbit.StateToElements(s, mu)
	if err != nil {
		return nil, err
	}
	s2, err := orbit.ElementsToState(el2, mu)
	if err != nil {
		return nil, err
	}
	roundTrip := s2.R.Sub(s.R).Norm()
	T := orbit.Period(10000, mu)
	rk, _, err := propagate.RK4(s, T, 5, mu)
	if err != nil {
		return nil, err
	}
	energyDrift := math.Abs(orbit.SpecificEnergy(rk, mu) - orbit.SpecificEnergy(s, mu))
	angMomDrift := math.Abs(orbit.AngularMomentum(rk).Norm() - orbit.AngularMomentum(s).Norm())
	return []validationCheck{
		{"LEO 400 km period", orbit.Period(leoA, mu), 5553.6243, 0.01, "s"},
		{"LEO 400 km circular speed", orbit.CircularSpeed(leoA, mu), 7.668558, 1e-6, "km/s"},
		{"LEO 400 km specific energy", orbit.SpecificEnergyFromA(leoA, mu), -29.403392, 1e-6, "km2/s2"},
		{"GEO period at a=42164 km", orbit.Period(orbit.GeoSemiMajorAxisKm, mu), 86163.5706, 0.01, "s"},
		{"GEO circular speed", orbit.CircularSpeed(orbit.GeoSemiMajorAxisKm, mu), 3.074666, 1e-6, "km/s"},
		{"Hohmann LEO300->GEO dv1", h.Dv1, 2.425730, 1e-6, "km/s"},
		{"Hohmann LEO300->GEO dv2", h.Dv2, 1.466824, 1e-6, "km/s"},
		{"Hohmann LEO300->GEO total dv", h.Total, 3.892554, 1e-6, "km/s"},
		{"Hohmann LEO300->GEO TOF", h.TOF, 18990.13, 0.05, "s"},
		{"Kepler E for M=0.1 e=0.9", E, 0.6308435276, 1e-9, "rad"},
		{"elements->state->elements->state |dr|", roundTrip, 0, 1e-6, "km"},
		{"RK4 energy drift, 1 period, 5 s steps", energyDrift, 0, 1e-6, "km2/s2"},
		{"RK4 angular momentum drift, 1 period", angMomDrift, 0, 1e-3, "km2/s"},
	}, nil
}
