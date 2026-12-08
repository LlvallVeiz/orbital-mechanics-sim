.PHONY: build test vet fmt check examples

build:
	go build -o orbital-mechanics-sim ./cmd/orbital-mechanics-sim

test:
	go test ./...

vet:
	go vet ./...

fmt:
	gofmt -l .

check: fmt vet test

examples: build
	./orbital-mechanics-sim elements -a 6778.137 -e 0.001 -i 51.6 -raan 40 -argp 90 -nu 0 > examples/output/leo400-elements.txt
	./orbital-mechanics-sim propagate -a 10000 -e 0.2 -i 30 -raan 80 -argp 45 -nu 0 -dt 2488 -method both -step 5 > examples/output/propagate-eccentric.txt
	./orbital-mechanics-sim hohmann -r1-alt 300 -r2 42164 -rb 80000 > examples/output/hohmann-leo300-geo.txt
	./orbital-mechanics-sim validate > examples/output/validate.txt
	./orbital-mechanics-sim batch -in examples/orbits.csv -out examples/output/batch-summary.csv
