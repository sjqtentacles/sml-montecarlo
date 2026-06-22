(* montecarlo.sml

   Implementation of `MONTECARLO` as a functor over a `sml-prng` RANDOM
   generator, plus a default `MonteCarlo` instantiated with SplitMix64.

   Every estimator threads the generator `state` through a pure tail-recursive
   loop, accumulating Σf and Σf² so the mean and an unbiased sample variance
   (Bessel-corrected) follow in closed form. Because the draws come from a
   deterministic generator and all arithmetic is IEEE `real`, the estimate for
   a given seed and sample count is identical on every run and compiler. *)

functor MonteCarloFn (R : RANDOM) :> MONTECARLO where type rng = R.state =
struct
  type rng = R.state

  type estimate = { estimate : real, stderr : real, samples : int }

  exception MonteCarlo of string

  (* From Σy, Σy² and the count produce (mean, sampleVariance). The variance is
     clamped at 0 to absorb the tiny negative values rounding can produce. *)
  fun moments (sum, sumSq, n) =
    let
      val nr   = real n
      val mean = sum / nr
      val var  = if n > 1 then (sumSq - nr * mean * mean) / (nr - 1.0) else 0.0
      val var  = if var < 0.0 then 0.0 else var
    in
      (mean, var)
    end

  fun integrate { f, a, b, n } s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      val width = b - a
      fun loop (0, s, sum, sumSq) = (s, sum, sumSq)
        | loop (k, s, sum, sumSq) =
            let
              val (u, s') = R.real01 s
              val x = a + width * u
              val y = f x
            in
              loop (k - 1, s', sum + y, sumSq + y * y)
            end
      val (s', sum, sumSq) = loop (n, s0, 0.0, 0.0)
      val (mean, var) = moments (sum, sumSq, n)
    in
      ({ estimate = width * mean
       , stderr   = Real.abs width * Math.sqrt (var / real n)
       , samples  = n }, s')
    end

  fun integrateAntithetic { f, a, b, n } s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      val width = b - a
      (* draw `pairs` pairs; each pair contributes two function values *)
      val pairs = (n + 1) div 2
      fun loop (0, s, sum, sumSq) = (s, sum, sumSq)
        | loop (k, s, sum, sumSq) =
            let
              val (u, s') = R.real01 s
              val y1 = f (a + width * u)
              val y2 = f (a + width * (1.0 - u))
            in
              loop (k - 1, s', sum + y1 + y2, sumSq + y1 * y1 + y2 * y2)
            end
      val (s', sum, sumSq) = loop (pairs, s0, 0.0, 0.0)
      val m = pairs * 2
      val (mean, var) = moments (sum, sumSq, m)
    in
      ({ estimate = width * mean
       , stderr   = Real.abs width * Math.sqrt (var / real m)
       , samples  = m }, s')
    end

  fun integrateBox { f, box, n } s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      val () = if null box then raise MonteCarlo "box must be non-empty"
               else ()
      val volume = List.foldl (fn ((lo, hi), acc) => acc * (hi - lo)) 1.0 box
      (* draw one coordinate per interval, threading the generator state *)
      fun point (s, []) = ([], s)
        | point (s, (lo, hi) :: rest) =
            let
              val (u, s') = R.real01 s
              val (xs, s'') = point (s', rest)
            in
              ((lo + (hi - lo) * u) :: xs, s'')
            end
      fun loop (0, s, sum, sumSq) = (s, sum, sumSq)
        | loop (k, s, sum, sumSq) =
            let
              val (xs, s') = point (s, box)
              val y = f xs
            in
              loop (k - 1, s', sum + y, sumSq + y * y)
            end
      val (s', sum, sumSq) = loop (n, s0, 0.0, 0.0)
      val (mean, var) = moments (sum, sumSq, n)
    in
      ({ estimate = volume * mean
       , stderr   = Real.abs volume * Math.sqrt (var / real n)
       , samples  = n }, s')
    end

  fun expectation { g, a, b, n } s0 =
    let
      val width = b - a
      val ({ estimate, stderr, samples }, s') =
        integrate { f = g, a = a, b = b, n = n } s0
    in
      (* E[g] = integral / (b - a) *)
      ({ estimate = estimate / width
       , stderr   = stderr / Real.abs width
       , samples  = samples }, s')
    end

  fun estimatePi n s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      fun loop (0, s, hits) = (s, hits)
        | loop (k, s, hits) =
            let
              val (x, s1) = R.real01 s
              val (y, s2) = R.real01 s1
              val inside = x * x + y * y <= 1.0
            in
              loop (k - 1, s2, if inside then hits + 1 else hits)
            end
      val (s', hits) = loop (n, s0, 0)
      val nr = real n
      val phat = real hits / nr
    in
      ({ estimate = 4.0 * phat
       , stderr   = 4.0 * Math.sqrt (phat * (1.0 - phat) / nr)
       , samples  = n }, s')
    end
end

structure MonteCarlo = MonteCarloFn (SplitMix64)
