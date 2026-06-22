(* support.sml -- shared helpers for the sml-montecarlo tests.

   Estimates are floating point, so comparisons go through an explicit epsilon
   (`approx`) rather than string or structural equality: `Real.toString`
   differs between MLton and Poly/ML. Each Monte-Carlo estimate is pinned twice:
   to its EXACT deterministic value for the fixed seed + N (tight `eps`), and to
   the analytic truth within a sane band. The default `MonteCarlo` is
   `MonteCarloFn (SplitMix64)`. *)

structure Support =
struct
  val eps = 1E~9

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))
  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  val seeded = SplitMix64.seed
end
