(* test_integrate.sml -- Monte-Carlo integration.

   Each estimate is pinned BOTH to its exact deterministic value for the fixed
   seed + N (tolerance `eps` = 1e-9), AND to the analytic truth within a sane
   band. The exact values were measured once and are byte-identical under MLton
   and Poly/ML:
     INT_0^1 x dx   ~ 0.499420211188   (true 0.5)
     INT_0^1 x^2 dx ~ 0.333722753381   (true 1/3)
     INT_0^pi sin   ~ 1.997710492158   (true 2.0)
   Antithetic variates make the linear integrand exact (0.5, stderr 0). *)

structure IntegrateTests =
struct
  open Support
  structure MC = MonteCarlo

  fun run () =
    let
      val () = Harness.section "INT_0^1 x dx  (true 0.5)"
      val (r1, _) = MC.integrate { f = fn x => x, a = 0.0, b = 1.0, n = 100000 }
                      (seeded 0w20260621)
      val () = checkApprox "pinned exact estimate"
                 (0.499420211188, #estimate r1)
      val () = checkApproxTol 0.01 "within band of 0.5" (0.5, #estimate r1)
      val () = Harness.checkBool "stderr positive" (true, #stderr r1 > 0.0)
      val () = Harness.checkInt "sample count" (100000, #samples r1)

      val () = Harness.section "INT_0^1 x^2 dx  (true 1/3)"
      val (r2, _) = MC.integrate { f = fn x => x * x, a = 0.0, b = 1.0, n = 100000 }
                      (seeded 0w20260622)
      val () = checkApprox "pinned exact estimate"
                 (0.333722753381, #estimate r2)
      val () = checkApproxTol 0.01 "within band of 1/3"
                 (1.0 / 3.0, #estimate r2)

      val () = Harness.section "INT_0^pi sin x dx  (true 2.0)"
      val (r3, _) = MC.integrate { f = Math.sin, a = 0.0, b = Math.pi, n = 100000 }
                      (seeded 0w20260623)
      val () = checkApprox "pinned exact estimate"
                 (1.997710492158, #estimate r3)
      val () = checkApproxTol 0.02 "within band of 2.0" (2.0, #estimate r3)

      val () = Harness.section "antithetic variates (linear -> exact)"
      val (r4, _) = MC.integrateAntithetic
                      { f = fn x => x, a = 0.0, b = 1.0, n = 100000 }
                      (seeded 0w20260625)
      (* each antithetic pair (u, 1-u) sums to exactly 1, so the mean is
         exactly 0.5 regardless of the draw and the pair means have no spread
         at all. *)
      val () = checkApprox "antithetic linear is exactly 0.5"
                 (0.5, #estimate r4)
      val () = checkApproxTol 0.0 "antithetic linear stderr is 0"
                 (0.0, #stderr r4)

      val () = Harness.section "antithetic stderr is over pair means"
      (* f symmetric about the midpoint: both halves of a pair are equal, so
         50000 pairs carry the information of 50000 draws, not 100000.
         var f = 1/180, so stderr = sqrt (1 / 180 / 50000) = 0.0003333 *)
      val (rs, _) = MC.integrateAntithetic
                      { f = fn x => (x - 0.5) * (x - 0.5), a = 0.0, b = 1.0
                      , n = 100000 } (seeded 0w1)
      val () = checkApproxTol 0.000005 "symmetric integrand"
                 (Math.sqrt (1.0 / 180.0 / 50000.0), #stderr rs)

      val () = Harness.section "stderr with a large mean"
      (* adding a constant must not change the spread; var of U[0,1] is 1/12 *)
      fun shifted x = 1.0E8 + x
      fun sd n = Math.sqrt (1.0 / 12.0 / real n)
      val (l1, _) = MC.integrate { f = shifted, a = 0.0, b = 1.0, n = 100000 }
                      (seeded 0w20260621)
      val () = checkApproxTol 0.00001 "integrate, n = 100000"
                 (sd 100000, #stderr l1)
      val (l2, _) = MC.integrate { f = shifted, a = 0.0, b = 1.0, n = 1000 }
                      (seeded 0w7)
      val () = checkApproxTol 0.0005 "integrate, n = 1000" (sd 1000, #stderr l2)
      val (l3, _) = MC.integrateBox
                      { f = fn [x] => shifted x | _ => 0.0
                      , box = [(0.0, 1.0)], n = 1000 } (seeded 0w7)
      val () = checkApproxTol 0.0005 "integrateBox, n = 1000"
                 (sd 1000, #stderr l3)
      val (l4, _) = MC.integrateAntithetic
                      { f = fn x => 1.0E8 + x * x, a = 0.0, b = 1.0, n = 2000 }
                      (seeded 0w7)
      (* pair mean = u^2 - u + 1/2 + const, again with variance 1/180 *)
      val () = checkApproxTol 0.0002 "integrateAntithetic, 1000 pairs"
                 (Math.sqrt (1.0 / 180.0 / 1000.0), #stderr l4)

      val () = Harness.section "too few samples for a standard error"
      fun id (x : real) = x
      fun infinite name (r : MC.estimate) =
        Harness.checkBool name (true, Real.== (#stderr r, Real.posInf))
      val () = infinite "integrate n = 1"
                 (#1 (MC.integrate { f = id, a = 0.0, b = 1.0, n = 1 }
                        (seeded 0w1)))
      val () = infinite "integrateBox n = 1"
                 (#1 (MC.integrateBox { f = fn _ => 1.0, box = [(0.0, 1.0)]
                                      , n = 1 } (seeded 0w1)))
      val () = infinite "expectation n = 1"
                 (#1 (MC.expectation { g = id, a = 0.0, b = 1.0, n = 1 }
                        (seeded 0w1)))
      val () = infinite "antithetic n = 2 is one pair"
                 (#1 (MC.integrateAntithetic
                        { f = id, a = 0.0, b = 1.0, n = 2 } (seeded 0w1)))
      val (a3, _) = MC.integrateAntithetic
                      { f = id, a = 0.0, b = 1.0, n = 3 } (seeded 0w1)
      val () = checkApproxTol 0.0 "antithetic n = 3 is two pairs"
                 (0.0, #stderr a3)
      val () = Harness.checkInt "antithetic n = 3 draws 4" (4, #samples a3)
      val (z1, _) = MC.integrate { f = id, a = 1.0, b = 1.0, n = 1 }
                      (seeded 0w1)
      val () = checkApproxTol 0.0 "zero-width interval is exact"
                 (0.0, #stderr z1)

      val () = Harness.section "box integration (R^n)"
      (* INT INT_[0,1]^2 (x + y) = 1.0 *)
      val (r5, _) = MC.integrateBox
                      { f = fn [x, y] => x + y | _ => 0.0
                      , box = [(0.0, 1.0), (0.0, 1.0)], n = 100000 }
                      (seeded 0w20260626)
      val () = checkApprox "pinned exact estimate"
                 (1.000009746947, #estimate r5)
      val () = checkApproxTol 0.01 "within band of 1.0" (1.0, #estimate r5)
      (* volume of [0,2] x [0,3] with f = 1 is exactly 6.0 *)
      val (r6, _) = MC.integrateBox
                      { f = fn _ => 1.0, box = [(0.0, 2.0), (0.0, 3.0)]
                      , n = 100000 }
                      (seeded 0w20260627)
      val () = checkApprox "constant integrand = volume = 6.0"
                 (6.0, #estimate r6)
      val () = checkApprox "constant integrand stderr is 0" (0.0, #stderr r6)

      val () = Harness.section "expectation under Uniform[0,1]"
      val (r7, _) = MC.expectation { g = fn x => x, a = 0.0, b = 1.0, n = 100000 }
                      (seeded 0w20260628)
      val () = checkApprox "pinned exact E[x]" (0.500892545024, #estimate r7)
      val () = checkApproxTol 0.01 "within band of 0.5" (0.5, #estimate r7)
      val (r8, _) = MC.expectation { g = fn x => x, a = 1.0, b = 1.0, n = 10 }
                      (seeded 0w1)
      val () = checkApprox "degenerate interval estimate" (1.0, #estimate r8)
      val () = checkApprox "degenerate interval stderr" (0.0, #stderr r8)
      val (r9, _) = MC.expectation { g = fn x => x, a = 1.0, b = 1.0, n = 1 }
                      (seeded 0w1)
      val () = checkApprox "degenerate interval, one draw" (1.0, #estimate r9)
      val () = checkApproxTol 0.0 "degenerate interval, one draw, stderr"
                 (0.0, #stderr r9)

      val () = Harness.section "argument validation"
      val () = Harness.checkRaises "n <= 0 raises"
                 (fn () => MC.integrate { f = fn x => x, a = 0.0, b = 1.0, n = 0 }
                             (seeded 0w1))
      val () = Harness.checkBool "antithetic count not representable"
                 (true,
                  case Int.maxInt of
                      NONE => true
                    | SOME m =>
                        (ignore (MC.integrateAntithetic
                                   { f = fn _ => raise Fail "sampled"
                                   , a = 0.0, b = 1.0, n = m } (seeded 0w1));
                         false)
                        handle MC.MonteCarlo _ => true | _ => false)
      val () = Harness.checkRaises "empty box raises"
                 (fn () => MC.integrateBox
                             { f = fn _ => 1.0, box = [], n = 10 } (seeded 0w1))
    in
      ()
    end
end
