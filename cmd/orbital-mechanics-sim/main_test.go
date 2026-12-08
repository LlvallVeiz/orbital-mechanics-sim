package main

import (
	"bytes"
	"os"
	"path/filepath"
	"strings"
	"testing"
)

func runOK(t *testing.T, args ...string) string {
	t.Helper()
	var buf bytes.Buffer
	if err := run(args, &buf); err != nil {
		t.Fatalf("run %v: %v", args, err)
	}
	return buf.String()
}

func TestElementsSubcommand(t *testing.T) {
	out := runOK(t, "elements", "-a", "6778.137", "-e", "0.001", "-i", "51.6", "-raan", "40", "-argp", "90", "-nu", "0")
	if !strings.Contains(out, "period_s    = 5553.6243") {
		t.Fatalf("output:\n%s", out)
	}
}

func TestStateSubcommand(t *testing.T) {
	out := runOK(t, "state", "-rx", "8000", "-ry", "0", "-rz", "0", "-vx", "0", "-vy", "7.732404", "-vz", "0")
	// vy is given to 6 decimals, so a comes back as 10000.001 km.
	if !strings.Contains(out, "a_km        = 10000.00") {
		t.Fatalf("output:\n%s", out)
	}
}

func TestPropagateSubcommand(t *testing.T) {
	out := runOK(t, "propagate", "-a", "10000", "-e", "0.2", "-dt", "100", "-method", "both", "-step", "5")
	if !strings.Contains(out, "rk4_steps = 20") || !strings.Contains(out, "position_diff_km =") {
		t.Fatalf("output:\n%s", out)
	}
	out = runOK(t, "propagate", "-a", "10000", "-e", "0.2", "-dt", "100", "-method", "analytic")
	if !strings.Contains(out, "method = analytic") {
		t.Fatalf("output:\n%s", out)
	}
	var buf bytes.Buffer
	if err := run([]string{"propagate", "-method", "euler"}, &buf); err == nil {
		t.Fatal("unknown method: want error, got nil")
	}
}

func TestHohmannSubcommand(t *testing.T) {
	out := runOK(t, "hohmann", "-r1-alt", "300", "-r2", "42164")
	if !strings.Contains(out, "dv_total_km_s = 3.892554") {
		t.Fatalf("output:\n%s", out)
	}
	out = runOK(t, "hohmann", "-r1-alt", "300", "-r2", "42164", "-rb", "80000")
	if !strings.Contains(out, "cheaper = hohmann") {
		t.Fatalf("output:\n%s", out)
	}
	var buf bytes.Buffer
	if err := run([]string{"hohmann"}, &buf); err == nil {
		t.Fatal("missing radii: want error, got nil")
	}
}

func TestValidateSubcommand(t *testing.T) {
	out := runOK(t, "validate")
	if !strings.Contains(out, "13/13 checks passed") {
		t.Fatalf("output:\n%s", out)
	}
	if strings.Contains(out, "FAIL") {
		t.Fatalf("validation failure:\n%s", out)
	}
}

func TestBatchSubcommand(t *testing.T) {
	dir := t.TempDir()
	in := filepath.Join(dir, "orbits.csv")
	outPath := filepath.Join(dir, "summary.csv")
	csvIn := "name,a_km,e,i_deg,raan_deg,argp_deg,nu_deg\nleo-400,6778.137,0,51.6,0,0,0\n"
	if err := os.WriteFile(in, []byte(csvIn), 0o644); err != nil {
		t.Fatal(err)
	}
	runOK(t, "batch", "-in", in, "-out", outPath)
	data, err := os.ReadFile(outPath)
	if err != nil {
		t.Fatal(err)
	}
	if !strings.Contains(string(data), "leo-400,92.5604") {
		t.Fatalf("batch output:\n%s", data)
	}
	// JSON to stdout.
	out := runOK(t, "batch", "-in", in, "-format", "json")
	if !strings.Contains(out, `"name": "leo-400"`) {
		t.Fatalf("json output:\n%s", out)
	}
	var buf bytes.Buffer
	if err := run([]string{"batch"}, &buf); err == nil {
		t.Fatal("missing -in: want error, got nil")
	}
}

func TestHelpAndUnknown(t *testing.T) {
	out := runOK(t, "help")
	if !strings.Contains(out, "subcommands:") {
		t.Fatalf("help output:\n%s", out)
	}
	out = runOK(t)
	if !strings.Contains(out, "usage:") {
		t.Fatalf("no-args output:\n%s", out)
	}
	var buf bytes.Buffer
	if err := run([]string{"frobnicate"}, &buf); err == nil {
		t.Fatal("unknown subcommand: want error, got nil")
	}
}
