(* test_pi.sml -- estimating pi by the unit-circle hit ratio.

   With SplitMix64 seed 0x20260624 and N = 1,000,000 the estimate is pinned to
   its exact deterministic value 3.141192 (byte-identical under both
   compilers), and is independently within a sane band of the true pi. *)

structure PiTests =
struct
  open Support
  structure MC = MonteCarlo

  fun run () =
    let
      val () = Harness.section "pi via hit ratio (N = 1,000,000)"
      val (r, _) = MC.estimatePi 1000000 (seeded 0w20260624)
      val () = checkApprox "pinned exact estimate" (3.141192000000, #estimate r)
      val () = checkApproxTol 0.01 "within band of pi" (Math.pi, #estimate r)
      val () = Harness.checkBool "stderr positive" (true, #stderr r > 0.0)
      val () = Harness.checkInt "sample count" (1000000, #samples r)

      val () = Harness.section "pi validation"
      val () = Harness.checkRaises "n <= 0 raises"
                 (fn () => MC.estimatePi 0 (seeded 0w1))
    in
      ()
    end
end
