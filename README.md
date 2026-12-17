<!-- ak-author -->
<p align="center">
  <a href="https://eng-amer-karim.vercel.app"><img src="author.png" width="88" height="88" alt="Eng. Amer Karim"></a><br>
  <a href="https://eng-amer-karim.vercel.app"><b>Eng. Amer Karim</b> — Senior 2027 · One Day or Day One</a>
</p>

---

# Amer Karim Integrator

Numerical integration in Go for physics and engineering work: work done from a force-displacement curve, area under a v-t graph, charge from a current curve. Four fixed methods plus an adaptive one, no dependencies, every method reporting what it cost.

[![CI](https://github.com/amerkarim114-hab/Amer-Karim-Integrator/actions/workflows/ci.yml/badge.svg)](https://github.com/amerkarim114-hab/Amer-Karim-Integrator/actions/workflows/ci.yml)

**Live demo:** https://amerkarim114-hab.github.io/Amer-Karim-Integrator/ - error against the exact value as the panel count doubles, plotted from the command's own output.

## Methods

| Function | Rule | Order | Exact for |
|---|---|---|---|
| `Midpoint(f, a, b, n)` | midpoint | 2 | linears |
| `Trapezoid(f, a, b, n)` | composite trapezoid | 2 | linears |
| `Simpson(f, a, b, n)` | composite Simpson, `n` even | 4 | cubics |
| `Gauss3(f, a, b, n)` | three-point Gauss-Legendre per panel | 6 | quintics |
| `AdaptiveSimpson(f, a, b, tol, maxDepth)` | Simpson with subdivision | 4 | until `tol` is met |

Each returns a `Result` with the value, the panel count, the number of integrand evaluations, the method name and, where the method can estimate it, an absolute error bound (`EstErr`, `HasEst`).

`Table(f, a, b, panels, method)` runs one method over a list of panel counts, and `Order(errN, err2N)` returns the observed convergence order `log2(e_n / e_2n)`.

Errors are typed: `ErrBadInterval` for a non-finite interval or `a > b`, `ErrBadPanels` for a panel count the method cannot use. Nothing returns `NaN` silently.

## Command

```bash
go build -o integrate ./cmd/integrate

./integrate -f spring -a 0 -b 0.1 -n 10 -method simpson
```

```
integrand spring on [0, 0.1]
method    simpson
panels    10
evals     11
value     1.000000000000
exact     1.000000000000
error     2.220e-16
```

A convergence table, which is what the demo page plots:

```bash
./integrate -table -f exp -a 0 -b 1 -method simpson
```

```
integrand exp on [0, 1], method simpson, exact 1.718281828459
  panels      evals              value      error      order
       2          3     1.718861151877   5.79e-04          -
       4          5     1.718318841922   3.70e-05       3.97
       8          9     1.718284154700   2.33e-06       3.99
      16         17     1.718281974052   1.46e-07       4.00
      32         33     1.718281837562   9.10e-09       4.00
```

Integrands available: `x2`, `x3`, `sin`, `exp`, `spring` (F = 200x, the work done by a spring), `sqrt`, `peak`, `gauss`. Each carries its exact integral, so the command reports the true error rather than an estimate.

The adaptive method on a hard integrand:

```bash
./integrate -f peak -a 0 -b 1 -method adaptive -tol 1e-10
```

```
value     0.145256825585
exact     0.145256825569
error     1.501e-11
est error 2.175e-09
evals     357
```

## Use as a library

```go
import integ "github.com/amerkarim114-hab/Amer-Karim-Integrator"

r, err := integ.Simpson(func(x float64) float64 { return 200 * x }, 0, 0.1, 10)
// r.Value = 1 J, the work done stretching a 200 N/m spring by 0.1 m
```

## Tests

```bash
go test ./...
go vet ./...
```

The suite covers: Simpson exact for cubics and Gauss3 exact for quintics; trapezoid and midpoint exact for linears; five known integrals to 1e-8; the observed convergence order of trapezoid (about 2) and Simpson (about 4) when the panel count doubles; the adaptive method meeting its tolerance on a sharp peak at 1e-6, 1e-9 and 1e-12; agreement with Simpson on a smooth function; `Table` returning results in order with shrinking errors; every error path (odd panels, zero panels, `a > b`, NaN and infinite bounds, zero tolerance, zero depth); a zero-width interval integrating to 0; 500 random cubics against their exact integrals; and an evaluation counter proving `Trapezoid` with n = 10 makes 11 calls and `Gauss3` with n = 4 makes 12.

## CI

`.github/workflows/ci.yml` runs on every push and pull request: `go vet`, the tests, a build of the command, three smoke runs and a `gofmt` cleanliness check, on Go 1.21, 1.22 and 1.23.

## Licence

MIT. See [LICENSE](LICENSE).
