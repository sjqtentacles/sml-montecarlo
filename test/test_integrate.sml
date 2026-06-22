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
         exactly 0.5 regardless of the draw; the stderr still reflects the raw
         sample spread and is pinned to its deterministic value. *)
      val () = checkApprox "antithetic linear is exactly 0.5"
                 (0.5, #estimate r4)
      val () = checkApprox "antithetic pinned stderr"
                 (0.000913259337, #stderr r4)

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

      val () = Harness.section "argument validation"
      val () = Harness.checkRaises "n <= 0 raises"
                 (fn () => MC.integrate { f = fn x => x, a = 0.0, b = 1.0, n = 0 }
                             (seeded 0w1))
      val () = Harness.checkRaises "empty box raises"
                 (fn () => MC.integrateBox
                             { f = fn _ => 1.0, box = [], n = 10 } (seeded 0w1))
    in
      ()
    end
end
