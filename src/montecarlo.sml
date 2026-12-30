(* montecarlo.sml

   Implementation of `MONTECARLO` as a functor over a `sml-prng` RANDOM
   generator, plus a default `MonteCarlo` instantiated with SplitMix64.

   Every estimator threads the generator `state` through a pure tail-recursive
   loop, accumulating Σf for the mean and, by Welford's update, the sum of
   squared deviations for an unbiased (Bessel-corrected) sample variance. Because the draws come from a
   deterministic generator and all arithmetic is IEEE `real`, the estimate for
   a given seed and sample count is identical on every run and compiler. *)

functor MonteCarloFn (R : RANDOM) :> MONTECARLO where type rng = R.state =
struct
  type rng = R.state

  type estimate = { estimate : real, stderr : real, samples : int }

  exception MonteCarlo of string

  (* Welford accumulator: observation count (as a real), running mean, and sum
     of squared deviations from it. Unlike Σy² - n·mean² this does not cancel
     when the mean is large compared with the spread. *)
  val start = (0.0, 0.0, 0.0)
  fun push (y, (c, mean, m2)) =
    let
      val c'    = c + 1.0
      val d     = y - mean
      val mean' = mean + d / c'
    in
      (c', mean', m2 + d * (y - mean'))
    end

  (* Standard error of `scale` times the mean of the pushed observations. One
     observation has no sample standard deviation, so the error is then
     infinite, unless the scale is 0 and the scaled mean is exact. *)
  fun stdError (scale, (c, _, m2)) =
    if c < 2.0 then (if Real.== (scale, 0.0) then 0.0 else Real.posInf)
    else Real.abs scale * Math.sqrt (m2 / (c - 1.0) / c)

  (* Draw `n` uniform samples of f on [a, a + width]: Σf, the accumulator over
     f, and the advanced generator state. *)
  fun sample (f, a, width, n) s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      fun loop (0, s, sum, acc) = (sum, acc, s)
        | loop (k, s, sum, acc) =
            let
              val (u, s') = R.real01 s
              val y = f (a + width * u)
            in
              loop (k - 1, s', sum + y, push (y, acc))
            end
    in
      loop (n, s0, 0.0, start)
    end

  fun integrate { f, a, b, n } s0 =
    let
      val width = b - a
      val (sum, acc, s') = sample (f, a, width, n) s0
    in
      ({ estimate = width * (sum / real n)
       , stderr   = stdError (width, acc)
       , samples  = n }, s')
    end

  fun integrateAntithetic { f, a, b, n } s0 =
    let
      val () = if n <= 0 then raise MonteCarlo "sample count must be positive"
               else ()
      val width = b - a
      (* draw `pairs` pairs; each pair contributes two function values *)
      val pairs = n div 2 + n mod 2
      val () = case Int.maxInt of
                   SOME m => if pairs > m div 2
                             then raise MonteCarlo "sample count too large"
                             else ()
                 | NONE => ()
      (* The two values of a pair are correlated, so the independent
         observations behind the standard error are the pair means. *)
      fun loop (0, s, sum, acc) = (s, sum, acc)
        | loop (k, s, sum, acc) =
            let
              val (u, s') = R.real01 s
              val y1 = f (a + width * u)
              val y2 = f (a + width * (1.0 - u))
            in
              loop (k - 1, s', sum + y1 + y2, push ((y1 + y2) / 2.0, acc))
            end
      val (s', sum, acc) = loop (pairs, s0, 0.0, start)
      val m = pairs * 2
    in
      ({ estimate = width * (sum / real m)
       , stderr   = stdError (width, acc)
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
      fun loop (0, s, sum, acc) = (s, sum, acc)
        | loop (k, s, sum, acc) =
            let
              val (xs, s') = point (s, box)
              val y = f xs
            in
              loop (k - 1, s', sum + y, push (y, acc))
            end
      val (s', sum, acc) = loop (n, s0, 0.0, start)
    in
      ({ estimate = volume * (sum / real n)
       , stderr   = stdError (volume, acc)
       , samples  = n }, s')
    end

  (* The mean itself, not integral / (b - a), so a = b is well defined: every
     draw is then g(a), and even a single one is exact. *)
  fun expectation { g, a, b, n } s0 =
    let
      val (sum, acc, s') = sample (g, a, b - a, n) s0
    in
      ({ estimate = sum / real n
       , stderr   = stdError (if Real.== (a, b) then 0.0 else 1.0, acc)
       , samples  = n }, s')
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
