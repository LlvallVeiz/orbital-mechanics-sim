// Package batch reads lists of orbits from CSV or JSON, computes a
// summary row for each, and writes the summaries back as CSV or JSON.
// Input angles are in degrees (the human-facing convention); conversion
// to radians happens here, at the boundary.
package batch

import (
	"encoding/csv"
	"encoding/json"
	"fmt"
	"io"
	"math"
	"strconv"
	"strings"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
)

// OrbitInput is one input orbit. JSON field names match the CSV header.
type OrbitInput struct {
	Name    string  `json:"name"`
	A       float64 `json:"a_km"`
	E       float64 `json:"e"`
	IDeg    float64 `json:"i_deg"`
	RAANDeg float64 `json:"raan_deg"`
	ArgPDeg float64 `json:"argp_deg"`
	NuDeg   float64 `json:"nu_deg"`
}

// Elements converts the input to library elements (radians).
func (in OrbitInput) Elements() orbit.Elements {
	d := math.Pi / 180
	return orbit.Elements{
		A: in.A, E: in.E,
		I: in.IDeg * d, RAAN: in.RAANDeg * d, ArgP: in.ArgPDeg * d, Nu: in.NuDeg * d,
	}
}

// Summary is one output row: derived quantities for one input orbit.
type Summary struct {
	Name           string  `json:"name"`
	PeriodMin      float64 `json:"period_min"`
	PeriapsisAltKm float64 `json:"periapsis_alt_km"`
	ApoapsisAltKm  float64 `json:"apoapsis_alt_km"`
	EnergyKm2S2    float64 `json:"energy_km2_s2"`
	AngMomKm2S     float64 `json:"angmom_km2_s"`
	RadiusKm       float64 `json:"radius_km"`
	SpeedKmS       float64 `json:"speed_km_s"`
	PositionKm     string  `json:"position_km"`
	VelocityKmS    string  `json:"velocity_km_s"`
}

// Summarize computes the summary row for one orbit around Earth.
func Summarize(in OrbitInput) (Summary, error) {
	el := in.Elements()
	state, err := orbit.ElementsToState(el, orbit.MuEarth)
	if err != nil {
		return Summary{}, fmt.Errorf("batch: orbit %q: %w", in.Name, err)
	}
	speed, err := orbit.VisVivaSpeed(state.R.Norm(), el.A, orbit.MuEarth)
	if err != nil {
		return Summary{}, fmt.Errorf("batch: orbit %q: %w", in.Name, err)
	}
	return Summary{
		Name:           in.Name,
		PeriodMin:      orbit.Period(el.A, orbit.MuEarth) / 60,
		PeriapsisAltKm: el.PeriapsisRadius() - orbit.EarthEquatorialRadiusKm,
		ApoapsisAltKm:  el.ApoapsisRadius() - orbit.EarthEquatorialRadiusKm,
		EnergyKm2S2:    orbit.SpecificEnergyFromA(el.A, orbit.MuEarth),
		AngMomKm2S:     el.AngularMomentumMagnitude(orbit.MuEarth),
		RadiusKm:       state.R.Norm(),
		SpeedKmS:       speed,
		PositionKm:     state.R.String(),
		VelocityKmS:    state.V.String(),
	}, nil
}

// SummarizeAll summarizes every input, stopping at the first error.
func SummarizeAll(inputs []OrbitInput) ([]Summary, error) {
	out := make([]Summary, 0, len(inputs))
	for _, in := range inputs {
		s, err := Summarize(in)
		if err != nil {
			return nil, err
		}
		out = append(out, s)
	}
	return out, nil
}

// CSVHeader is the expected input header, in order.
var CSVHeader = []string{"name", "a_km", "e", "i_deg", "raan_deg", "argp_deg", "nu_deg"}

// ReadCSV reads orbit inputs from CSV with the CSVHeader header row.
func ReadCSV(r io.Reader) ([]OrbitInput, error) {
	records, err := csv.NewReader(r).ReadAll()
	if err != nil {
		return nil, fmt.Errorf("batch: reading CSV: %w", err)
	}
	if len(records) == 0 {
		return nil, fmt.Errorf("batch: empty CSV input")
	}
	header := records[0]
	if len(header) != len(CSVHeader) {
		return nil, fmt.Errorf("batch: CSV header %v, want %v", header, CSVHeader)
	}
	for i, want := range CSVHeader {
		if strings.TrimSpace(header[i]) != want {
			return nil, fmt.Errorf("batch: CSV header column %d is %q, want %q", i, header[i], want)
		}
	}
	var inputs []OrbitInput
	for ln, rec := range records[1:] {
		if len(rec) != len(CSVHeader) {
			return nil, fmt.Errorf("batch: CSV line %d has %d fields, want %d", ln+2, len(rec), len(CSVHeader))
		}
		nums := make([]float64, 6)
		for i := 0; i < 6; i++ {
			v, err := strconv.ParseFloat(strings.TrimSpace(rec[i+1]), 64)
			if err != nil {
				return nil, fmt.Errorf("batch: CSV line %d field %q: %w", ln+2, CSVHeader[i+1], err)
			}
			nums[i] = v
		}
		inputs = append(inputs, OrbitInput{
			Name: strings.TrimSpace(rec[0]),
			A:    nums[0], E: nums[1], IDeg: nums[2], RAANDeg: nums[3], ArgPDeg: nums[4], NuDeg: nums[5],
		})
	}
	return inputs, nil
}

// ReadJSON reads orbit inputs from a JSON array.
func ReadJSON(r io.Reader) ([]OrbitInput, error) {
	var inputs []OrbitInput
	if err := json.NewDecoder(r).Decode(&inputs); err != nil {
		return nil, fmt.Errorf("batch: reading JSON: %w", err)
	}
	return inputs, nil
}

// WriteCSV writes summaries as CSV with fixed decimal formatting.
func WriteCSV(w io.Writer, summaries []Summary) error {
	cw := csv.NewWriter(w)
	header := []string{"name", "period_min", "periapsis_alt_km", "apoapsis_alt_km", "energy_km2_s2", "angmom_km2_s", "radius_km", "speed_km_s", "position_km", "velocity_km_s"}
	if err := cw.Write(header); err != nil {
		return err
	}
	for _, s := range summaries {
		rec := []string{
			s.Name,
			strconv.FormatFloat(s.PeriodMin, 'f', 4, 64),
			strconv.FormatFloat(s.PeriapsisAltKm, 'f', 3, 64),
			strconv.FormatFloat(s.ApoapsisAltKm, 'f', 3, 64),
			strconv.FormatFloat(s.EnergyKm2S2, 'f', 6, 64),
			strconv.FormatFloat(s.AngMomKm2S, 'f', 4, 64),
			strconv.FormatFloat(s.RadiusKm, 'f', 3, 64),
			strconv.FormatFloat(s.SpeedKmS, 'f', 6, 64),
			s.PositionKm,
			s.VelocityKmS,
		}
		if err := cw.Write(rec); err != nil {
			return err
		}
	}
	cw.Flush()
	return cw.Error()
}

// WriteJSON writes summaries as an indented JSON array.
func WriteJSON(w io.Writer, summaries []Summary) error {
	enc := json.NewEncoder(w)
	enc.SetIndent("", "  ")
	return enc.Encode(summaries)
}
