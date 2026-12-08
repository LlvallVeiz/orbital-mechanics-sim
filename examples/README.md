# Examples

Input scenarios and the real outputs produced from them. Regenerate
everything with `make examples` from the repository root (or run the
commands below by hand).

## Inputs

- `orbits.csv` — five orbits for batch mode: a 400 km LEO, an 800 km
  sun-synchronous-like orbit, the eccentric validation orbit
  (a = 10000 km, e = 0.2), a Molniya-like orbit (a = 26560 km,
  e = 0.72), and GEO. Columns: `name,a_km,e,i_deg,raan_deg,argp_deg,nu_deg`.
- `orbits.json` — the same format as JSON (LEO, eccentric, GEO).

## Outputs (in `output/`)

- `leo400-elements.txt` — `orbital-mechanics-sim elements -a 6778.137 -e 0.001 -i 51.6 -raan 40 -argp 90 -nu 0`
- `propagate-eccentric.txt` — `orbital-mechanics-sim propagate -a 10000 -e 0.2 -i 30 -raan 80 -argp 45 -nu 0 -dt 2488 -method both -step 5`
- `hohmann-leo300-geo.txt` — `orbital-mechanics-sim hohmann -r1-alt 300 -r2 42164 -rb 80000`
- `validate.txt` — `orbital-mechanics-sim validate`
- `batch-summary.csv` — `orbital-mechanics-sim batch -in examples/orbits.csv -out examples/output/batch-summary.csv`
- `batch-summary.json` — `orbital-mechanics-sim batch -in examples/orbits.json -format json`

All numbers in these files are copied verbatim into the README
examples; if a number changes, regenerate the outputs and update the
README in the same commit.
