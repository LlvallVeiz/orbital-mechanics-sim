package batch

import (
	"bytes"
	"math"
	"strings"
	"testing"
)

const sampleCSV = `name,a_km,e,i_deg,raan_deg,argp_deg,nu_deg
leo-400,6778.137,0.001,51.6,40,90,0
eccentric-test,10000,0.2,30,80,45,0
`

func TestReadCSV(t *testing.T) {
	inputs, err := ReadCSV(strings.NewReader(sampleCSV))
	if err != nil {
		t.Fatal(err)
	}
	if len(inputs) != 2 || inputs[0].Name != "leo-400" || inputs[1].A != 10000 {
		t.Fatalf("inputs: %+v", inputs)
	}
}

func TestReadCSVErrors(t *testing.T) {
	if _, err := ReadCSV(strings.NewReader("")); err == nil {
		t.Fatal("empty input: want error, got nil")
	}
	if _, err := ReadCSV(strings.NewReader("name,a_km\nx,7000\n")); err == nil {
		t.Fatal("short header: want error, got nil")
	}
	bad := "name,a_km,e,i_deg,raan_deg,argp_deg,nu_deg\nx,not-a-number,0,0,0,0,0\n"
	if _, err := ReadCSV(strings.NewReader(bad)); err == nil {
		t.Fatal("bad number: want error, got nil")
	}
}

func TestReadJSON(t *testing.T) {
	js := `[{"name":"geo","a_km":42164,"e":0.0002,"i_deg":0.05,"raan_deg":10,"argp_deg":20,"nu_deg":200}]`
	inputs, err := ReadJSON(strings.NewReader(js))
	if err != nil {
		t.Fatal(err)
	}
	if len(inputs) != 1 || inputs[0].Name != "geo" {
		t.Fatalf("inputs: %+v", inputs)
	}
	if _, err := ReadJSON(strings.NewReader("{not json")); err == nil {
		t.Fatal("bad JSON: want error, got nil")
	}
}

func TestSummarizeHandValues(t *testing.T) {
	// LEO 400 km circular-ish: period 92.5604 min (docs/VALIDATION.md).
	s, err := Summarize(OrbitInput{Name: "leo-400", A: 6778.137, E: 0, IDeg: 51.6})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(s.PeriodMin-92.5604) > 1e-3 {
		t.Fatalf("period: got %.4f min", s.PeriodMin)
	}
	if math.Abs(s.PeriapsisAltKm-400) > 1e-9 || math.Abs(s.ApoapsisAltKm-400) > 1e-9 {
		t.Fatalf("apsis altitudes: %v %v", s.PeriapsisAltKm, s.ApoapsisAltKm)
	}
	if math.Abs(s.SpeedKmS-7.668558) > 1e-6 {
		t.Fatalf("speed: got %.6f", s.SpeedKmS)
	}
	// Eccentric test orbit at periapsis: radius 8000 km, speed 7.732404.
	s, err = Summarize(OrbitInput{Name: "eccentric-test", A: 10000, E: 0.2})
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(s.RadiusKm-8000) > 1e-9 || math.Abs(s.SpeedKmS-7.732404) > 1e-6 {
		t.Fatalf("eccentric summary: %+v", s)
	}
	if math.Abs(s.EnergyKm2S2-(-19.9300)) > 1e-3 {
		t.Fatalf("energy: got %v", s.EnergyKm2S2)
	}
}

func TestSummarizeRejectsBadOrbit(t *testing.T) {
	if _, err := Summarize(OrbitInput{Name: "bad", A: 7000, E: 1.5}); err == nil {
		t.Fatal("e>1: want error, got nil")
	}
	if _, err := SummarizeAll([]OrbitInput{{Name: "ok", A: 7000}, {Name: "bad", A: -1}}); err == nil {
		t.Fatal("bad second orbit: want error, got nil")
	}
}

func TestWriteCSVAndJSON(t *testing.T) {
	inputs, err := ReadCSV(strings.NewReader(sampleCSV))
	if err != nil {
		t.Fatal(err)
	}
	summaries, err := SummarizeAll(inputs)
	if err != nil {
		t.Fatal(err)
	}
	var buf bytes.Buffer
	if err := WriteCSV(&buf, summaries); err != nil {
		t.Fatal(err)
	}
	out := buf.String()
	if !strings.Contains(out, "name,period_min") || !strings.Contains(out, "leo-400,92.5604") {
		t.Fatalf("CSV output:\n%s", out)
	}
	buf.Reset()
	if err := WriteJSON(&buf, summaries); err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(buf.String(), `"name": "eccentric-test"`) {
		t.Fatalf("JSON output:\n%s", buf.String())
	}
}

func TestElementsConversion(t *testing.T) {
	el := OrbitInput{A: 7000, IDeg: 90, RAANDeg: 180}.Elements()
	if math.Abs(el.I-math.Pi/2) > 1e-12 || math.Abs(el.RAAN-math.Pi) > 1e-12 {
		t.Fatalf("elements: %+v", el)
	}
}
