package propagate

import (
	"fmt"
	"math"

	"github.com/LlvallVeiz/orbital-mechanics-sim/internal/orbit"
)

// derivative returns d(state)/dt = (v, −μr/r³) for the two-body problem.
func derivative(s orbit.State, mu float64) orbit.State {
	r := s.R.Norm()
	accel := s.R.Scale(-mu / (r * r * r))
	return orbit.State{R: s.V, V: accel}
}

func addScaled(s, d orbit.State, scale float64) orbit.State {
	return orbit.State{
		R: s.R.Add(d.R.Scale(scale)),
		V: s.V.Add(d.V.Scale(scale)),
	}
}

// rk4Step advances one classical fourth-order Runge–Kutta step of size h
// (h may be negative for backward propagation).
func rk4Step(s orbit.State, h, mu float64) orbit.State {
	k1 := derivative(s, mu)
	k2 := derivative(addScaled(s, k1, h/2), mu)
	k3 := derivative(addScaled(s, k2, h/2), mu)
	k4 := derivative(addScaled(s, k3, h), mu)
	return orbit.State{
		R: s.R.Add(k1.R.Add(k2.R.Scale(2)).Add(k3.R.Scale(2)).Add(k4.R).Scale(h / 6)),
		V: s.V.Add(k1.V.Add(k2.V.Scale(2)).Add(k3.V.Scale(2)).Add(k4.V).Scale(h / 6)),
	}
}

// RK4 propagates s by dt seconds with fixed-step RK4. The step size
// argument is a positive magnitude; the final step is shortened so the
// integration lands exactly on dt. It returns the final state and the
// number of steps taken.
func RK4(s orbit.State, dt, step, mu float64) (orbit.State, int, error) {
	if step <= 0 {
		return orbit.State{}, 0, fmt.Errorf("propagate: step %g must be positive", step)
	}
	if s.R.Norm() == 0 {
		return orbit.State{}, 0, fmt.Errorf("propagate: zero position vector")
	}
	if dt == 0 {
		return s, 0, nil
	}
	h := step
	if dt < 0 {
		h = -step
	}
	steps := int(math.Ceil(math.Abs(dt) / step))
	cur := s
	elapsed := 0.0
	for i := 0; i < steps; i++ {
		hi := h
		if remaining := dt - elapsed; math.Abs(remaining) < math.Abs(h) {
			hi = remaining
		}
		cur = rk4Step(cur, hi, mu)
		elapsed += hi
	}
	return cur, steps, nil
}

// RK4Samples propagates like RK4 and also returns sampled states,
// including the initial state and the final state, spaced at most
// sampleEvery seconds apart (the integration step is step). It is used
// for trajectory listings; physics accuracy is governed by step, not by
// the sampling interval.
func RK4Samples(s orbit.State, dt, step, sampleEvery, mu float64) ([]orbit.State, []float64, error) {
	if step <= 0 || sampleEvery <= 0 {
		return nil, nil, fmt.Errorf("propagate: step and sample interval must be positive")
	}
	states := []orbit.State{s}
	times := []float64{0}
	if dt == 0 {
		return states, times, nil
	}
	h := step
	if dt < 0 {
		h = -step
	}
	cur := s
	elapsed := 0.0
	nextSample := sampleEvery
	if dt < 0 {
		nextSample = -sampleEvery
	}
	for math.Abs(elapsed) < math.Abs(dt) {
		hi := h
		if remaining := dt - elapsed; math.Abs(remaining) < math.Abs(h) {
			hi = remaining
		}
		cur = rk4Step(cur, hi, mu)
		elapsed += hi
		if (dt > 0 && elapsed >= nextSample) || (dt < 0 && elapsed <= nextSample) || elapsed == dt {
			states = append(states, cur)
			times = append(times, elapsed)
			nextSample += math.Copysign(sampleEvery, dt)
		}
	}
	return states, times, nil
}
