# sml-montecarlo

[![CI](https://github.com/sjqtentacles/sml-montecarlo/actions/workflows/ci.yml/badge.svg)](https://github.com/sjqtentacles/sml-montecarlo/actions/workflows/ci.yml)

Seeded Monte-Carlo integration and estimation in pure Standard ML — 1-D and
multi-dimensional integration with a mean/standard-error estimator, antithetic
variance reduction, expectation under a uniform law, and a π estimate by the
unit-circle hit ratio. Built on
[`sml-prng`](https://github.com/sjqtentacles/sml-prng) for deterministic,
seedable sampling. No FFI, no external dependencies, and **deterministic**,
byte-identically under both [MLton](http://mlton.org/) and
[Poly/ML](https://www.polyml.org/).

## Status

- 43 assertions, green on MLton and Poly/ML.
- Basis-library + vendored `sml-prng` only; deterministic across compilers.
- Every estimator is **pure and seedable**: the generator state is threaded
  through each draw, so a given seed + sample count produces the *exact* same
  estimate on every run, machine, and compiler. The suite pins each estimate
  both to its exact deterministic value (`eps = 1e-9`) and to the analytic
  truth within a sane band.
- Vendors `sml-prng` (Layout B), so the repo builds standalone.

## Install

With [`smlpkg`](https://github.com/diku-dk/smlpkg):

```
smlpkg add github.com/sjqtentacles/sml-montecarlo
smlpkg sync
```

Include the MLB from your own (it pulls in the vendored `sml-prng`):

```
local
  $(SML_LIB)/basis/basis.mlb
  lib/github.com/sjqtentacles/sml-montecarlo/... (via smlpkg)
in
  ...
end
```

This brings `structure MonteCarlo` (and the vendored generators) into scope.

## Quick start

```sml
(* INT_0^1 x dx ~ 0.5, threading a fixed seed *)
val (r1, s1) = MonteCarlo.integrate
                 { f = fn x => x, a = 0.0, b = 1.0, n = 100000 }
                 (SplitMix64.seed 0w20260621)
val est = #estimate r1        (* 0.499420211188... *)
val se  = #stderr r1          (* standard error *)

(* INT_0^pi sin x dx ~ 2.0 *)
val (r2, _) = MonteCarlo.integrate
                { f = Math.sin, a = 0.0, b = Math.pi, n = 100000 } s1

(* antithetic variates: exact for a linear integrand *)
val (r3, _) = MonteCarlo.integrateAntithetic
                { f = fn x => x, a = 0.0, b = 1.0, n = 100000 }
                (SplitMix64.seed 0w20260625)        (* #estimate = 0.5 exactly *)

(* integrate over a box in R^n *)
val (r4, _) = MonteCarlo.integrateBox
                { f = fn [x, y] => x + y | _ => 0.0
                , box = [(0.0, 1.0), (0.0, 1.0)], n = 100000 }
                (SplitMix64.seed 0w20260626)        (* ~ 1.0 *)

(* pi by the unit-circle hit ratio *)
val (rp, _) = MonteCarlo.estimatePi 1000000 (SplitMix64.seed 0w20260624)
(* #estimate rp = 3.141192 *)
```

## API (`signature MONTECARLO`)

```sml
type rng       (* the generator state, e.g. SplitMix64.state *)
type estimate = { estimate : real, stderr : real, samples : int }
exception MonteCarlo of string

val integrate           : { f : real -> real, a : real, b : real, n : int }
                          -> rng -> estimate * rng
val integrateAntithetic : { f : real -> real, a : real, b : real, n : int }
                          -> rng -> estimate * rng
val integrateBox        : { f : real list -> real, box : (real * real) list
                          , n : int }
                          -> rng -> estimate * rng
val expectation         : { g : real -> real, a : real, b : real, n : int }
                          -> rng -> estimate * rng
val estimatePi          : int -> rng -> estimate * rng
```

The library is a functor
`MonteCarloFn (R : RANDOM) :> MONTECARLO where type rng = R.state` over a
[`sml-prng`](https://github.com/sjqtentacles/sml-prng) generator. The default
`structure MonteCarlo = MonteCarloFn (SplitMix64)`, so its `rng` is
`SplitMix64.state`; instantiate `MonteCarloFn` yourself to sample with
`Xoshiro256ss` or `Pcg32` instead.

### Conventions

- `integrate` draws `n` uniform samples in `[a, b]` and returns
  `estimate = (b - a) · mean(f)` with `stderr = |b - a| · s / sqrt n`, where
  `s` is the **sample** (Bessel-corrected) standard deviation of `f` over the
  draws. With a single draw `s` is undefined and `stderr` is `Real.posInf`.
- `integrateAntithetic` pairs each uniform `u` with `1 - u`; `n` is rounded up
  to an even number of draws. For a linear integrand the estimate is **exact**
  (each pair sums to a constant), so `INT_0^1 x dx = 0.5` exactly, with
  `stderr` 0. The `stderr` is taken over the independent pair means, and is
  `Real.posInf` for a single pair.
- `integrateBox` integrates over the product of the given intervals, scaling
  the mean by the box volume.
- `estimatePi` returns `4 · (hits / n)` where a hit is a point in the unit
  square with `x² + y² <= 1`.
- **Determinism is the core invariant**: the same seed + `n` gives the same
  estimate bit-for-bit. Real comparisons in the suite use an explicit epsilon;
  each estimate is pinned to its exact value *and* bounded against the truth.

## Build & test

```
make test        # MLton
make test-poly   # Poly/ML
make all-tests   # both
make example     # build + run examples/demo.sml
make clean
```

Both compilers run the same strict-TDD suite, seeded with fixed vectors and
pinned to exact deterministic values (byte-identical across compilers):
`INT_0^1 x dx = 0.499420211188` (true 0.5), `INT_0^1 x^2 dx = 0.333722753381`
(true 1/3), `INT_0^pi sin = 1.997710492158` (true 2.0), the box integral
`INT_[0,1]^2 (x+y) = 1.000009746947` (true 1.0), the exact constant-volume and
antithetic-linear cases, and `pi = 3.141192` for N = 1,000,000 (true π) — each
also checked within a sane band of its analytic value, plus same-seed
reproducibility.

## Example

`make example` prints a table of integral estimates (estimate, stderr, true
value, absolute error) and a π estimate from fixed seeds (output is
byte-identical under MLton and Poly/ML):

```
=== sml-montecarlo demo =======================================

Seeded Monte-Carlo estimates  (N = 100000, pi uses N = 1000000)

  Quantity            Estimate      StdErr        True      AbsErr
  INT_0^1 x dx        0.499420    0.000914    0.500000    0.000580
  INT_0^1 x^2 dx      0.333723    0.000943    0.333333    0.000389
  INT_0^pi sin x      1.997710    0.003056    2.000000    0.002290
  INT_0^2 e^x dx      6.406833    0.011318    6.389056    0.017777
  pi (hit ratio)      3.141192    0.001642    3.141593    0.000401

Antithetic variates  (INT_0^1 x dx, linear -> exact)
  estimate = 0.500000   (exact 0.5; each pair u + (1-u) = 1)

===============================================================
```

The committed asset is [`assets/demo.txt`](assets/demo.txt).

### Poly/ML note

CI builds Poly/ML 5.9.1 from source rather than using the Ubuntu package
(Poly/ML 5.7.1), whose X86 code generator crashes (`asGenReg raised while
compiling`) on heavy real-arithmetic code. See `.github/workflows/ci.yml`.

## License

MIT — see [LICENSE](LICENSE).
