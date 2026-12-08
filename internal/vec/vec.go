// Package vec provides small 3D vector operations used by the orbital
// mechanics packages. Vectors are plain values; every operation returns a
// new vector and never mutates its operands.
package vec

import (
	"errors"
	"fmt"
	"math"
)

// Vec3 is a three-dimensional vector. Units are the caller's responsibility
// (kilometres for position, kilometres per second for velocity).
type Vec3 struct {
	X float64
	Y float64
	Z float64
}

// Add returns a+b.
func (a Vec3) Add(b Vec3) Vec3 { return Vec3{a.X + b.X, a.Y + b.Y, a.Z + b.Z} }

// Sub returns a-b.
func (a Vec3) Sub(b Vec3) Vec3 { return Vec3{a.X - b.X, a.Y - b.Y, a.Z - b.Z} }

// Scale returns s*a.
func (a Vec3) Scale(s float64) Vec3 { return Vec3{a.X * s, a.Y * s, a.Z * s} }

// Dot returns the scalar product a·b.
func (a Vec3) Dot(b Vec3) float64 { return a.X*b.X + a.Y*b.Y + a.Z*b.Z }

// Cross returns the vector product a×b.
func (a Vec3) Cross(b Vec3) Vec3 {
	return Vec3{
		a.Y*b.Z - a.Z*b.Y,
		a.Z*b.X - a.X*b.Z,
		a.X*b.Y - a.Y*b.X,
	}
}

// NormSq returns |a|² without a square root.
func (a Vec3) NormSq() float64 { return a.Dot(a) }

// Norm returns |a|.
func (a Vec3) Norm() float64 { return math.Sqrt(a.NormSq()) }

// Unit returns a/|a|. It returns an error for the zero vector, whose
// direction is undefined.
func (a Vec3) Unit() (Vec3, error) {
	n := a.Norm()
	if n == 0 {
		return Vec3{}, errors.New("vec: unit vector of zero vector is undefined")
	}
	return a.Scale(1 / n), nil
}

// AngleBetween returns the angle in radians, in [0, π], between a and b.
// It returns an error if either vector is zero.
func AngleBetween(a, b Vec3) (float64, error) {
	na, nb := a.Norm(), b.Norm()
	if na == 0 || nb == 0 {
		return 0, errors.New("vec: angle with zero vector is undefined")
	}
	c := a.Dot(b) / (na * nb)
	// Clamp against floating-point drift outside [-1, 1].
	c = math.Max(-1, math.Min(1, c))
	return math.Acos(c), nil
}

// String formats the vector as "(x, y, z)" with six decimals.
func (a Vec3) String() string {
	return fmt.Sprintf("(%.6f, %.6f, %.6f)", a.X, a.Y, a.Z)
}
