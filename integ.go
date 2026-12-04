// Amer Karim Integrator (Go): trapezoid and Simpson rules, e.g. work = integral of F dx, area under v-t graph.
package main

import ("errors"; "fmt")

func Trapezoid(f func(float64) float64, a, b float64, n int) (float64, error) {
	if n < 1 { return 0, errors.New("n must be >= 1") }
	h := (b - a) / float64(n); s := (f(a) + f(b)) / 2
	for i := 1; i < n; i++ { s += f(a + float64(i)*h) }
	return s * h, nil
}
func Simpson(f func(float64) float64, a, b float64, n int) (float64, error) {
	if n < 2 || n%2 != 0 { return 0, errors.New("n must be even and >= 2") }
	h := (b - a) / float64(n); s := f(a) + f(b)
	for i := 1; i < n; i++ { w := 4.0; if i%2 == 0 { w = 2.0 }; s += w * f(a+float64(i)*h) }
	return s * h / 3, nil
}
func main() {
	// work done by a spring F = 200x from 0 to 0.1 m: W = 1 J
	w, _ := Simpson(func(x float64) float64 { return 200 * x }, 0, 0.1, 10)
	fmt.Printf("W = %.6f J\n", w)
}
