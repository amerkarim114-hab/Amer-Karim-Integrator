// Package integ is Amer Karim's numerical integrator for physics and engineering work:
// work from a force-displacement curve, area under a v-t graph, charge from a current curve.
//
// Methods: midpoint, trapezoid, Simpson (composite), three-point Gauss-Legendre per panel,
// and an adaptive Simpson that subdivides until its error estimate meets a tolerance.
//
// Every call returns a Result carrying the value, the panel count, how many times the
// integrand was evaluated and, where the method can estimate it, the absolute error bound.
package integ

import (
	"errors"
	"fmt"
	"math"
)

var (
	// ErrBadInterval is returned when the interval is not finite or a > b.
	ErrBadInterval = errors.New("integ: interval must be finite with a <= b")
	// ErrBadPanels is returned when the panel count is outside the method's range.
	ErrBadPanels = errors.New("integ: panel count out of range for this method")
)

// F is an integrand.
type F func(float64) float64

// Result is one integration: the value, how it was computed, and what it cost.
type Result struct {
	Value  float64
	Panels int
	Evals  int
	Method string
	EstErr float64 // estimated absolute error
	HasEst bool    // whether EstErr is meaningful for this method
}

func checkInterval(a, b float64) error {
	if math.IsNaN(a) || math.IsNaN(b) || math.IsInf(a, 0) || math.IsInf(b, 0) {
		return fmt.Errorf("%w: a=%v b=%v", ErrBadInterval, a, b)
	}
	if a > b {
		return fmt.Errorf("%w: a=%v > b=%v", ErrBadInterval, a, b)
	}
	return nil
}

// Midpoint uses the midpoint rule with n panels.
func Midpoint(f F, a, b float64, n int) (Result, error) {
	if err := checkInterval(a, b); err != nil {
		return Result{}, err
	}
	if n < 1 {
		return Result{}, fmt.Errorf("%w: n=%d", ErrBadPanels, n)
	}
	h := (b - a) / float64(n)
	s := 0.0
	for i := 0; i < n; i++ {
		s += f(a + (float64(i)+0.5)*h)
	}
	return Result{Value: s * h, Panels: n, Evals: n, Method: "midpoint"}, nil
}

// Trapezoid uses the composite trapezoid rule with n panels.
func Trapezoid(f F, a, b float64, n int) (Result, error) {
	if err := checkInterval(a, b); err != nil {
		return Result{}, err
	}
	if n < 1 {
		return Result{}, fmt.Errorf("%w: n=%d", ErrBadPanels, n)
	}
	h := (b - a) / float64(n)
	s := (f(a) + f(b)) / 2
	for i := 1; i < n; i++ {
		s += f(a + float64(i)*h)
	}
	return Result{Value: s * h, Panels: n, Evals: n + 1, Method: "trapezoid"}, nil
}

// Simpson uses the composite Simpson rule. n must be even and at least 2.
func Simpson(f F, a, b float64, n int) (Result, error) {
	if err := checkInterval(a, b); err != nil {
		return Result{}, err
	}
	if n < 2 || n%2 != 0 {
		return Result{}, fmt.Errorf("%w: n must be even and >= 2, got %d", ErrBadPanels, n)
	}
	h := (b - a) / float64(n)
	s := f(a) + f(b)
	for i := 1; i < n; i++ {
		w := 4.0
		if i%2 == 0 {
			w = 2.0
		}
		s += w * f(a+float64(i)*h)
	}
	return Result{Value: s * h / 3, Panels: n, Evals: n + 1, Method: "simpson"}, nil
}

// Gauss3 uses the three-point Gauss-Legendre rule on each of n panels.
// It integrates polynomials up to degree 5 exactly on every panel.
func Gauss3(f F, a, b float64, n int) (Result, error) {
	if err := checkInterval(a, b); err != nil {
		return Result{}, err
	}
	if n < 1 {
		return Result{}, fmt.Errorf("%w: n=%d", ErrBadPanels, n)
	}
	nodes := [3]float64{-math.Sqrt(3.0 / 5.0), 0, math.Sqrt(3.0 / 5.0)}
	weights := [3]float64{5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0}
	h := (b - a) / float64(n)
	s := 0.0
	for i := 0; i < n; i++ {
		mid := a + (float64(i)+0.5)*h
		for k := 0; k < 3; k++ {
			s += weights[k] * f(mid+(h/2)*nodes[k])
		}
	}
	return Result{Value: s * h / 2, Panels: n, Evals: 3 * n, Method: "gauss3"}, nil
}

// AdaptiveSimpson subdivides a panel until the difference between the one-panel and
// two-half-panel Simpson estimates is within tol, then returns Richardson's correction
// plus that difference divided by 15 as the error bound.
func AdaptiveSimpson(f F, a, b, tol float64, maxDepth int) (Result, error) {
	if err := checkInterval(a, b); err != nil {
		return Result{}, err
	}
	if !(tol > 0) || math.IsNaN(tol) || math.IsInf(tol, 0) {
		return Result{}, errors.New("integ: tolerance must be a positive finite number")
	}
	if maxDepth < 1 {
		return Result{}, fmt.Errorf("%w: maxDepth=%d", ErrBadPanels, maxDepth)
	}

	evals := 0
	g := func(x float64) float64 {
		evals++
		return f(x)
	}

	var rec func(lo, hi, flo, fmid, fhi, whole float64, depth int) (float64, float64)
	rec = func(lo, hi, flo, fmid, fhi, whole float64, depth int) (float64, float64) {
		mid := (lo + hi) / 2
		flm := g((lo + mid) / 2)
		frm := g((mid + hi) / 2)
		left := (mid - lo) / 6 * (flo + 4*flm + fmid)
		right := (hi - mid) / 6 * (fmid + 4*frm + fhi)
		sum := left + right
		if depth >= maxDepth || math.Abs(sum-whole) <= 15*tol {
			return sum + (sum-whole)/15, math.Abs(sum-whole) / 15
		}
		lv, le := rec(lo, mid, flo, flm, fmid, left, depth+1)
		rv, re := rec(mid, hi, fmid, frm, fhi, right, depth+1)
		return lv + rv, le + re
	}

	fa, fb := g(a), g(b)
	fmid := g((a + b) / 2)
	whole := (b - a) / 6 * (fa + 4*fmid + fb)
	v, est := rec(a, b, fa, fmid, fb, whole, 0)
	return Result{
		Value:  v,
		Panels: 1,
		Evals:  evals,
		Method: "adaptive-simpson",
		EstErr: est,
		HasEst: true,
	}, nil
}

// Table runs one method over a list of panel counts, in the order given.
func Table(f F, a, b float64, panels []int, method string) ([]Result, error) {
	out := make([]Result, 0, len(panels))
	for _, n := range panels {
		var r Result
		var err error
		switch method {
		case "midpoint":
			r, err = Midpoint(f, a, b, n)
		case "trapezoid":
			r, err = Trapezoid(f, a, b, n)
		case "simpson":
			r, err = Simpson(f, a, b, n)
		case "gauss3":
			r, err = Gauss3(f, a, b, n)
		default:
			return nil, fmt.Errorf("integ: unknown method %q", method)
		}
		if err != nil {
			return nil, err
		}
		out = append(out, r)
	}
	return out, nil
}

// AbsErr returns |value - exact|, the measure the tests and the convergence table use.
func AbsErr(value, exact float64) float64 { return math.Abs(value - exact) }

// Order estimates the convergence order from two errors on panel counts n and 2n:
// order = log2(e_n / e_2n). It returns NaN when an error is zero.
func Order(errN, err2N float64) float64 {
	if errN == 0 || err2N == 0 {
		return math.NaN()
	}
	return math.Log2(errN / err2N)
}
