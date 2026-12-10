package integ

import (
	"math"
	"math/rand"
	"testing"
)

const tolStrict = 1e-12

func poly(c ...float64) F {
	// poly(1, 2, 3) = 1 + 2x + 3x^2
	return func(x float64) float64 {
		s := 0.0
		for i := len(c) - 1; i >= 0; i-- {
			s = s*x + c[i]
		}
		return s
	}
}

func exactPoly(c []float64, a, b float64) float64 {
	s := 0.0
	for i, k := range c {
		p := float64(i + 1)
		s += k * (math.Pow(b, p) - math.Pow(a, p)) / p
	}
	return s
}

func TestSimpsonIsExactForCubics(t *testing.T) {
	r, err := Simpson(poly(1, -2, 3, 4), 0, 2, 2)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Value-exactPoly([]float64{1, -2, 3, 4}, 0, 2)) > 1e-12 {
		t.Fatalf("simpson cubic: got %v", r.Value)
	}
	if r.Evals != 3 || r.Panels != 2 || r.Method != "simpson" {
		t.Fatalf("unexpected metadata: %+v", r)
	}
}

func TestGauss3IsExactForQuintics(t *testing.T) {
	c := []float64{2, -1, 0.5, 4, -3, 1}
	r, err := Gauss3(poly(c...), 0.5, 2.5, 3)
	if err != nil {
		t.Fatal(err)
	}
	want := exactPoly(c, 0.5, 2.5)
	if math.Abs(r.Value-want) > 1e-9*math.Max(1, math.Abs(want)) {
		t.Fatalf("gauss3 quintic: got %v want %v", r.Value, want)
	}
}

func TestTrapezoidIsExactForLinears(t *testing.T) {
	r, err := Trapezoid(poly(1, 3), 0, 4, 1)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Value-28) > tolStrict {
		t.Fatalf("trapezoid linear: got %v", r.Value)
	}
}

func TestMidpointIsExactForLinears(t *testing.T) {
	r, err := Midpoint(poly(1, 3), 0, 4, 7)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Value-28) > tolStrict {
		t.Fatalf("midpoint linear: got %v", r.Value)
	}
}

func TestKnownValues(t *testing.T) {
	cases := []struct {
		name  string
		f     F
		a, b  float64
		want  float64
		n     int
	}{
		{"sin 0..pi", math.Sin, 0, math.Pi, 2, 200},
		{"exp 0..1", math.Exp, 0, 1, math.E - 1, 100},
		{"1/x 1..e", func(x float64) float64 { return 1 / x }, 1, math.E, 1, 200},
		{"spring work", func(x float64) float64 { return 200 * x }, 0, 0.1, 1, 10},
		// sqrt has an infinite derivative at 0, so Simpson converges slowly there:
		// this case checks the value, not the tight tolerance used for smooth functions.
		{"sqrt 0..1", math.Sqrt, 0, 1, 2.0 / 3.0, 400},
	}
	for _, c := range cases {
		r, err := Simpson(c.f, c.a, c.b, c.n)
		if err != nil {
			t.Fatalf("%s: %v", c.name, err)
		}
		tol := 1e-8
		if c.name == "sqrt 0..1" {
			tol = 1e-4
		}
		if math.Abs(r.Value-c.want) > tol {
			t.Fatalf("%s: got %.12f want %.12f (tol %v)", c.name, r.Value, c.want, tol)
		}
	}
}

func TestConvergenceOrders(t *testing.T) {
	// Trapezoid is second order and Simpson fourth order on a smooth integrand:
	// doubling n must shrink the error by about 4 and 16 respectively.
	f := math.Exp
	exact := math.E - 1

	tr8, _ := Trapezoid(f, 0, 1, 8)
	tr16, _ := Trapezoid(f, 0, 1, 16)
	if o := Order(AbsErr(tr8.Value, exact), AbsErr(tr16.Value, exact)); o < 1.8 || o > 2.2 {
		t.Fatalf("trapezoid order %.3f, want about 2", o)
	}

	s8, _ := Simpson(f, 0, 1, 8)
	s16, _ := Simpson(f, 0, 1, 16)
	if o := Order(AbsErr(s8.Value, exact), AbsErr(s16.Value, exact)); o < 3.6 || o > 4.4 {
		t.Fatalf("simpson order %.3f, want about 4", o)
	}
}

func TestAdaptiveMeetsTolerance(t *testing.T) {
	// A function with a sharp feature, where a fixed grid needs many panels.
	f := func(x float64) float64 { return 1 / (1 + 400*(x-0.3)*(x-0.3)) }
	// exact: (atan(20*(1-0.3)) - atan(20*(0-0.3))) / 20 = (atan 14 + atan 6) / 20
	want := (math.Atan(14) + math.Atan(6)) / 20
	for _, tol := range []float64{1e-6, 1e-9, 1e-12} {
		r, err := AdaptiveSimpson(f, 0, 1, tol, 30)
		if err != nil {
			t.Fatal(err)
		}
		if !r.HasEst {
			t.Fatal("adaptive must report an error estimate")
		}
		got := math.Abs(r.Value - want)
		if got > 100*tol {
			t.Fatalf("tol %v: actual error %.3e exceeds 100x tolerance", tol, got)
		}
		if r.EstErr <= 0 {
			t.Fatalf("tol %v: error estimate must be positive, got %v", tol, r.EstErr)
		}
	}
}

func TestAdaptiveAgreesWithSimpsonOnSmoothFunction(t *testing.T) {
	r, err := AdaptiveSimpson(math.Sin, 0, math.Pi, 1e-12, 20)
	if err != nil {
		t.Fatal(err)
	}
	if math.Abs(r.Value-2) > 1e-10 {
		t.Fatalf("adaptive sin: got %.15f", r.Value)
	}
}

func TestTableRunsInOrder(t *testing.T) {
	panels := []int{2, 4, 8, 16}
	rs, err := Table(math.Exp, 0, 1, panels, "simpson")
	if err != nil {
		t.Fatal(err)
	}
	if len(rs) != len(panels) {
		t.Fatalf("got %d results", len(rs))
	}
	exact := math.E - 1
	prev := math.Inf(1)
	for i, r := range rs {
		e := AbsErr(r.Value, exact)
		if r.Panels != panels[i] {
			t.Fatalf("result %d has %d panels, want %d", i, r.Panels, panels[i])
		}
		if e > prev {
			t.Fatalf("error grew at n=%d: %.3e after %.3e", r.Panels, e, prev)
		}
		prev = e
	}
	if _, err := Table(math.Exp, 0, 1, panels, "gauss-kronrod"); err == nil {
		t.Fatal("unknown method must fail")
	}
}

func TestBadInputs(t *testing.T) {
	f := math.Sin
	if _, err := Trapezoid(f, 0, 1, 0); err == nil {
		t.Fatal("n=0 must fail")
	}
	if _, err := Midpoint(f, 0, 1, -3); err == nil {
		t.Fatal("negative n must fail")
	}
	if _, err := Simpson(f, 0, 1, 3); err == nil {
		t.Fatal("odd n must fail")
	}
	if _, err := Simpson(f, 0, 1, 0); err == nil {
		t.Fatal("n=0 must fail")
	}
	if _, err := Gauss3(f, 0, 1, 0); err == nil {
		t.Fatal("n=0 must fail")
	}
	if _, err := Simpson(f, 2, 1, 10); err == nil {
		t.Fatal("a > b must fail")
	}
	if _, err := Simpson(f, math.NaN(), 1, 10); err == nil {
		t.Fatal("NaN bound must fail")
	}
	if _, err := Simpson(f, 0, math.Inf(1), 10); err == nil {
		t.Fatal("infinite bound must fail")
	}
	if _, err := AdaptiveSimpson(f, 0, 1, 0, 10); err == nil {
		t.Fatal("zero tolerance must fail")
	}
	if _, err := AdaptiveSimpson(f, 0, 1, 1e-9, 0); err == nil {
		t.Fatal("maxDepth=0 must fail")
	}
}

func TestDegenerateIntervalIsZero(t *testing.T) {
	r, err := Simpson(math.Exp, 1, 1, 4)
	if err != nil {
		t.Fatal(err)
	}
	if r.Value != 0 {
		t.Fatalf("zero-width interval must integrate to 0, got %v", r.Value)
	}
}

func TestRandomPolynomialsAgainstExact(t *testing.T) {
	rng := rand.New(rand.NewSource(2))
	for i := 0; i < 500; i++ {
		c := []float64{rng.Float64()*5 - 2, rng.Float64()*5 - 2, rng.Float64()*5 - 2, rng.Float64()*5 - 2}
		hi := rng.Float64()*3 + 0.1
		f := poly(c...)
		want := exactPoly(c, 0, hi)
		s, err := Simpson(f, 0, hi, 4)
		if err != nil {
			t.Fatal(err)
		}
		if math.Abs(s.Value-want) > 1e-9*math.Max(1, math.Abs(want)) {
			t.Fatalf("simpson on random cubic: got %v want %v", s.Value, want)
		}
		g, err := Gauss3(f, 0, hi, 1)
		if err != nil {
			t.Fatal(err)
		}
		if math.Abs(g.Value-want) > 1e-9*math.Max(1, math.Abs(want)) {
			t.Fatalf("gauss3 on random cubic: got %v want %v", g.Value, want)
		}
	}
}

func TestEvaluationCountsAreHonest(t *testing.T) {
	calls := 0
	f := func(x float64) float64 { calls++; return x }
	if _, err := Trapezoid(f, 0, 1, 10); err != nil {
		t.Fatal(err)
	}
	if calls != 11 {
		t.Fatalf("trapezoid n=10 evaluated %d times, want 11", calls)
	}
	calls = 0
	if _, err := Gauss3(f, 0, 1, 4); err != nil {
		t.Fatal(err)
	}
	if calls != 12 {
		t.Fatalf("gauss3 n=4 evaluated %d times, want 12", calls)
	}
}
