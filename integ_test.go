package main
import ("math"; "testing"; "math/rand")
func TestExact(t *testing.T) {
	r, _ := Simpson(func(x float64) float64 { return x * x * x }, 0, 2, 2)
	if math.Abs(r-4) > 1e-12 { t.Fatal(r) } // Simpson is exact for cubics
	r, _ = Trapezoid(func(x float64) float64 { return 3*x + 1 }, 0, 4, 1)
	if math.Abs(r-28) > 1e-12 { t.Fatal(r) } // exact for linear
}
func TestSineAndErrors(t *testing.T) {
	r, _ := Simpson(math.Sin, 0, math.Pi, 200)
	if math.Abs(r-2) > 1e-8 { t.Fatal(r) }
	if _, err := Simpson(math.Sin, 0, 1, 3); err == nil { t.Fatal("odd n") }
	if _, err := Trapezoid(math.Sin, 0, 1, 0); err == nil { t.Fatal("n=0") }
}
func TestRandomPolys(t *testing.T) {
	rng := rand.New(rand.NewSource(2))
	for i := 0; i < 500; i++ {
		a, b, c, d := rng.Float64()*5, rng.Float64()*5, rng.Float64()*5, rng.Float64()*5
		hi := rng.Float64()*3 + 0.1
		f := func(x float64) float64 { return a + b*x + c*x*x + d*x*x*x }
		exact := a*hi + b*hi*hi/2 + c*hi*hi*hi/3 + d*hi*hi*hi*hi/4
		s, _ := Simpson(f, 0, hi, 4)
		if math.Abs(s-exact) > 1e-9*math.Max(1, math.Abs(exact)) { t.Fatal(s, exact) }
	}
}
