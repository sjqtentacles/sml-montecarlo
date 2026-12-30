(* montecarlo.sig

   Seeded Monte-Carlo integration and estimation in pure Standard ML,
   parameterised over a `sml-prng` generator so that every estimate is pure,
   reproducible, and byte-identical under MLton and Poly/ML.

   All estimators thread a generator `state`: the same seed and sample count
   yield the SAME estimate on every run, machine, and compiler. Each returns an
   `estimate` record carrying the point estimate, its standard error, and the
   number of samples drawn. *)

signature MONTECARLO =
sig
  (* The generator state type (e.g. `SplitMix64.state`). *)
  type rng

  (* A Monte-Carlo result: the estimate, its standard error, and sample count. *)
  type estimate = { estimate : real, stderr : real, samples : int }

  exception MonteCarlo of string   (* bad sample count / dimension *)

  (* --- one-dimensional integration --- *)

  (* Estimate ∫_a^b f(x) dx by drawing `n` uniform samples in [a, b]:
       estimate = (b - a) · mean(f),   stderr = (b - a) · s / sqrt n
     where s is the sample standard deviation of f over the draws. A single
     draw has no sample standard deviation, so for n = 1 the stderr is
     `Real.posInf` here, in `integrateBox` and in `expectation` (but 0.0 for an
     interval or box of zero volume, where the estimate is exact). *)
  val integrate           : { f : real -> real, a : real, b : real, n : int }
                            -> rng -> estimate * rng

  (* As `integrate`, but with antithetic variates: `n` is rounded up to an even
     number of draws; each uniform u is paired with 1 - u. Never worse than plain
     sampling for monotone integrands (and exact, with stderr 0, for linear f).
     The stderr is that of the mean of the independent pair means, so it is
     `Real.posInf` for a single pair (n <= 2) on a non-empty interval. Raises
     `MonteCarlo` if the rounded-up count is not representable as an `int`. *)
  val integrateAntithetic : { f : real -> real, a : real, b : real, n : int }
                            -> rng -> estimate * rng

  (* --- multi-dimensional integration over an axis-aligned box --- *)

  (* Estimate ∫_box f(x) dx over the product of the given [lo, hi] intervals by
     drawing `n` uniform points in the box:
       estimate = volume · mean(f),   stderr = volume · s / sqrt n. *)
  val integrateBox        : { f : real list -> real, box : (real * real) list
                            , n : int }
                            -> rng -> estimate * rng

  (* --- estimation helpers --- *)

  (* Estimate E[g(X)] for X ~ Uniform[a, b] (= integrate / (b - a); g(a) if a = b). *)
  val expectation         : { g : real -> real, a : real, b : real, n : int }
                            -> rng -> estimate * rng

  (* Estimate π by the unit-circle hit ratio: draw `n` points in the unit
     square and take 4 · (fraction with x² + y² <= 1). *)
  val estimatePi          : int -> rng -> estimate * rng
end
