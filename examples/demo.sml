(* demo.sml

   A deterministic tour of `sml-montecarlo`: a table of integral estimates
   (estimate, stderr, true value, absolute error) plus a pi estimate, each from
   a fixed SplitMix64 seed. The output is byte-identical across MLton and
   Poly/ML.

   Build and run with `make example`. *)

structure MC = MonteCarlo

fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun fmtD k x =
  let val s = fmt k x
  in if String.isPrefix "~" s then "-" ^ String.extract (s, 1, NONE) else s end
fun line s = print (s ^ "\n")
fun padR n s = StringCvt.padRight #" " n s
fun padL n s = StringCvt.padLeft  #" " n s

(* (label, estimate-record, true value) rows *)
val n = 100000
fun row1 (label, f, a, b, seed, truth) =
  let val (r, _) = MC.integrate { f = f, a = a, b = b, n = n } (SplitMix64.seed seed)
  in (label, #estimate r, #stderr r, truth) end

val rows =
  [ row1 ("INT_0^1 x dx",    fn x => x,   0.0, 1.0,      0w20260621, 0.5)
  , row1 ("INT_0^1 x^2 dx",  fn x => x*x, 0.0, 1.0,      0w20260622, 1.0/3.0)
  , row1 ("INT_0^pi sin x",  Math.sin,    0.0, Math.pi,  0w20260623, 2.0)
  , row1 ("INT_0^2 e^x dx",  Math.exp,    0.0, 2.0,      0w20260629,
          Math.exp 2.0 - 1.0) ]

val (piR, _) = MC.estimatePi 1000000 (SplitMix64.seed 0w20260624)
val piRow = ("pi (hit ratio)", #estimate piR, #stderr piR, Math.pi)

val allRows = rows @ [piRow]

val () = line "=== sml-montecarlo demo ======================================="
val () = line ""
val () = line ("Seeded Monte-Carlo estimates  (N = " ^ Int.toString n
               ^ ", pi uses N = 1000000)")
val () = line ""
val () = line ("  " ^ padR 16 "Quantity" ^ padL 12 "Estimate"
               ^ padL 12 "StdErr" ^ padL 12 "True" ^ padL 12 "AbsErr")
val () =
  List.app
    (fn (label, est, se, truth) =>
       line ("  " ^ padR 16 label
             ^ padL 12 (fmt 6 est)
             ^ padL 12 (fmt 6 se)
             ^ padL 12 (fmt 6 truth)
             ^ padL 12 (fmt 6 (Real.abs (est - truth)))))
    allRows
val () = line ""
val () = line "Antithetic variates  (INT_0^1 x dx, linear -> exact)"
val (anti, _) = MC.integrateAntithetic
                  { f = fn x => x, a = 0.0, b = 1.0, n = n } (SplitMix64.seed 0w20260625)
val () = line ("  estimate = " ^ fmt 6 (#estimate anti)
               ^ "   (exact 0.5; each pair u + (1-u) = 1)")
val () = line ""
val () = line "==============================================================="
