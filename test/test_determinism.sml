(* test_determinism.sml -- the core invariant.

   The same seed and sample count must produce the EXACT same estimate (this is
   what makes the byte-identical asset and cross-compiler reproducibility
   possible). Different seeds produce different estimates. Threaded state is
   advanced, so successive draws differ. *)

structure DeterminismTests =
struct
  open Support
  structure MC = MonteCarlo

  fun estOf seed =
    #estimate (#1 (MC.integrate { f = Math.sin, a = 0.0, b = Math.pi, n = 50000 }
                     (seeded seed)))

  fun run () =
    let
      val () = Harness.section "same seed -> identical estimate"
      val a = estOf 0w999
      val b = estOf 0w999
      (* tolerance 0.0 means bit-for-bit equality *)
      val () = checkApproxTol 0.0 "two runs, same seed, equal estimate" (a, b)

      val () = Harness.section "different seed -> different estimate"
      val c = estOf 0w1000
      val () = Harness.checkBool "estimates differ across seeds"
                 (true, Real.abs (a - c) > 0.0)

      val () = Harness.section "threaded state advances"
      val (_, s1) = MC.integrate { f = fn x => x, a = 0.0, b = 1.0, n = 1000 }
                      (seeded 0w7)
      val r2 = #estimate (#1 (MC.integrate
                 { f = fn x => x, a = 0.0, b = 1.0, n = 1000 } s1))
      val r1 = #estimate (#1 (MC.integrate
                 { f = fn x => x, a = 0.0, b = 1.0, n = 1000 } (seeded 0w7)))
      val () = Harness.checkBool "continuing the stream gives a fresh estimate"
                 (true, Real.abs (r1 - r2) > 0.0)
    in
      ()
    end
end
