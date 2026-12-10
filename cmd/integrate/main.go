// Command integrate evaluates a definite integral and, when the integrand has a known
// exact value, shows the error and the observed convergence order.
//
//	integrate -f exp -a 0 -b 1 -n 100 -method simpson
//	integrate -f peak -a 0 -b 1 -method adaptive -tol 1e-10
//	integrate -table -f sin -a 0 -b 3.141592653589793
package main

import (
	"flag"
	"fmt"
	"math"
	"os"

	integ "github.com/amerkarim114-hab/Amer-Karim-Integrator"
)

type function struct {
	name  string
	f     integ.F
	exact func(a, b float64) float64
	known bool
}

var functions = []function{
	{"x2", func(x float64) float64 { return x * x },
		func(a, b float64) float64 { return (b*b*b - a*a*a) / 3 }, true},
	{"x3", func(x float64) float64 { return x * x * x },
		func(a, b float64) float64 { return (b*b*b*b - a*a*a*a) / 4 }, true},
	{"sin", math.Sin,
		func(a, b float64) float64 { return math.Cos(a) - math.Cos(b) }, true},
	{"exp", math.Exp,
		func(a, b float64) float64 { return math.Exp(b) - math.Exp(a) }, true},
	{"spring", func(x float64) float64 { return 200 * x }, // F = kx with k = 200 N/m
		func(a, b float64) float64 { return 100 * (b*b - a*a) }, true},
	{"sqrt", math.Sqrt,
		func(a, b float64) float64 { return 2.0 / 3.0 * (math.Pow(b, 1.5) - math.Pow(a, 1.5)) }, true},
	{"peak", func(x float64) float64 { return 1 / (1 + 400*(x-0.3)*(x-0.3)) },
		func(a, b float64) float64 {
			return (math.Atan(20*(b-0.3)) - math.Atan(20*(a-0.3))) / 20
		}, true},
	{"gauss", func(x float64) float64 { return math.Exp(-x * x) },
		func(a, b float64) float64 { return math.Sqrt(math.Pi) / 2 * (math.Erf(b) - math.Erf(a)) }, true},
}

func find(name string) (function, bool) {
	for _, fn := range functions {
		if fn.name == name {
			return fn, true
		}
	}
	return function{}, false
}

func main() {
	var (
		fname  = flag.String("f", "exp", "integrand: x2, x3, sin, exp, spring, sqrt, peak, gauss")
		a      = flag.Float64("a", 0, "lower limit")
		b      = flag.Float64("b", 1, "upper limit")
		n      = flag.Int("n", 100, "panels")
		method = flag.String("method", "simpson", "midpoint, trapezoid, simpson, gauss3, adaptive")
		tol    = flag.Float64("tol", 1e-10, "tolerance for the adaptive method")
		table  = flag.Bool("table", false, "run a convergence table instead of a single value")
		depth  = flag.Int("depth", 30, "maximum recursion depth for the adaptive method")
	)
	flag.Parse()

	fn, ok := find(*fname)
	if !ok {
		fmt.Fprintf(os.Stderr, "unknown integrand %q\n", *fname)
		flag.Usage()
		os.Exit(2)
	}

	if *table {
		panels := []int{2, 4, 8, 16, 32, 64, 128, 256}
		if *method == "midpoint" || *method == "trapezoid" || *method == "gauss3" {
			panels = []int{1, 2, 4, 8, 16, 32, 64, 128}
		}
		rows, err := integ.Table(fn.f, *a, *b, panels, *method)
		if err != nil {
			fmt.Fprintln(os.Stderr, "error:", err)
			os.Exit(1)
		}
		exact := fn.exact(*a, *b)
		fmt.Printf("integrand %s on [%g, %g], method %s, exact %.12f\n", fn.name, *a, *b, *method, exact)
		fmt.Printf("%8s %10s %18s %10s %10s\n", "panels", "evals", "value", "error", "order")
		prevErr := math.NaN()
		for _, r := range rows {
			e := integ.AbsErr(r.Value, exact)
			order := integ.Order(prevErr, e)
			orderText := "-"
			if !math.IsNaN(order) {
				orderText = fmt.Sprintf("%.2f", order)
			}
			fmt.Printf("%8d %10d %18.12f %10.2e %10s\n", r.Panels, r.Evals, r.Value, e, orderText)
			prevErr = e
		}
		return
	}

	var res integ.Result
	var err error
	switch *method {
	case "midpoint":
		res, err = integ.Midpoint(fn.f, *a, *b, *n)
	case "trapezoid":
		res, err = integ.Trapezoid(fn.f, *a, *b, *n)
	case "simpson":
		res, err = integ.Simpson(fn.f, *a, *b, *n)
	case "gauss3":
		res, err = integ.Gauss3(fn.f, *a, *b, *n)
	case "adaptive":
		res, err = integ.AdaptiveSimpson(fn.f, *a, *b, *tol, *depth)
	default:
		fmt.Fprintf(os.Stderr, "unknown method %q\n", *method)
		os.Exit(2)
	}
	if err != nil {
		fmt.Fprintln(os.Stderr, "error:", err)
		os.Exit(1)
	}

	fmt.Printf("integrand %s on [%g, %g]\n", fn.name, *a, *b)
	fmt.Printf("method    %s\n", res.Method)
	fmt.Printf("panels    %d\n", res.Panels)
	fmt.Printf("evals     %d\n", res.Evals)
	fmt.Printf("value     %.12f\n", res.Value)
	if fn.known {
		exact := fn.exact(*a, *b)
		fmt.Printf("exact     %.12f\n", exact)
		fmt.Printf("error     %.3e\n", integ.AbsErr(res.Value, exact))
	}
	if res.HasEst {
		fmt.Printf("est error %.3e\n", res.EstErr)
	}
}
