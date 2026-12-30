(* test_rk45.sml -- Dormand-Prince adaptive RK4(5): tolerance control.

   The adaptive controller keeps each step's embedded 4th/5th-order error
   estimate under `tol`.  We check that:
     1. The trajectory lands exactly on t1.
     2. For y' = -y the final value tracks e^(-t1) comfortably below a modest
        multiple of the requested tolerance.
     3. Tightening `tol` reduces the achieved error (the controller actually
        responds to the tolerance).
     4. Energy of the harmonic oscillator is conserved to within tolerance. *)

structure Rk45Tests =
struct
  open Support
  structure O = Ode

  val pi = 3.14159265358979323846

  fun run () =
    let
      val () = Harness.section "rk45: lands on t1 and tracks the analytic solution"

      val traj = O.rk45 { f = decay, y0 = Array.fromList [1.0]
                        , t0 = 0.0, t1 = 2.0, h = 0.1, tol = 1E~6 }
      val () = checkApproxTol 1E~12 "rk45 final time is exactly t1"
                 (2.0, finalTime traj)
      val () = checkApproxTol 1E~5 "rk45 y(2) ~ e^-2 within tol band"
                 (Math.exp (~2.0), finalComp 0 traj)

      val () = Harness.section "rk45: tightening tol reduces error"

      fun errWith tol =
        Real.abs (finalComp 0
          (O.rk45 { f = decay, y0 = Array.fromList [1.0]
                  , t0 = 0.0, t1 = 2.0, h = 0.5, tol = tol }) - Math.exp (~2.0))
      val eLoose = errWith 1E~3
      val eTight = errWith 1E~8
      val () = Harness.check "rk45 smaller tol => smaller (or equal) error"
                 (eTight <= eLoose + 1E~12)
      val () = Harness.check "rk45 tight tol error stays small"
                 (eTight < 1E~5)

      val () = Harness.section "rk45: keeps local error under tol (energy)"

      val osc = O.rk45 { f = oscillator, y0 = Array.fromList [1.0, 0.0]
                       , t0 = 0.0, t1 = 20.0 * pi, h = 0.1, tol = 1E~8 }
      val () = checkApproxTol 1E~12 "rk45 oscillator lands on t1"
                 (20.0 * pi, finalTime osc)
      val () = checkApproxTol 1E~5 "rk45 energy conserved within tol"
                 (0.5, energy (finalState osc))

      val () = Harness.section "rk45: errors instead of endless runs"

      fun go (f, t0, t1, h, tol) () =
        O.rk45 { f = limited 100000 f, y0 = Array.fromList [1.0]
               , t0 = t0, t1 = t1, h = h, tol = tol }
      fun same (a, b) = Real.== (a, b) orelse (Real.isNan a andalso Real.isNan b)
      fun badStep h (O.BadStep b) = same (b, h)
        | badStep _ _ = false
      fun badTol tol (O.BadTolerance b) = same (b, tol)
        | badTol _ _ = false
      fun nonFinite t (O.NonFinite b) = same (b, t)
        | nonFinite _ _ = false
      fun underflowNear t (O.StepUnderflow b) = Real.abs (b - t) < 1E~3
        | underflowNear _ _ = false

      val () = checkError "rk45 h=0" (badStep 0.0) (go (decay, 0.0, 2.0, 0.0, 1E~6))
      val () = checkError "rk45 h<0" (badStep ~0.1) (go (decay, 0.0, 2.0, ~0.1, 1E~6))
      val () = checkError "rk45 h=nan" (badStep nan) (go (decay, 0.0, 2.0, nan, 1E~6))
      val () = checkError "rk45 tol=0" (badTol 0.0) (go (decay, 0.0, 2.0, 0.1, 0.0))
      val () = checkError "rk45 tol<0" (badTol ~1.0) (go (decay, 0.0, 2.0, 0.1, ~1.0))
      val () = checkError "rk45 tol=nan" (badTol nan) (go (decay, 0.0, 2.0, 0.1, nan))
      val () = checkError "rk45 t1=inf" (nonFinite inf) (go (decay, 0.0, inf, 0.1, 1E~6))
      val () = checkError "rk45 t1=nan" (nonFinite nan) (go (decay, 0.0, nan, 0.1, 1E~6))

      (* y' = y^2, y(0) = 1 has the solution 1 / (1 - t). *)
      fun square (_ : real, y : real array) =
        Array.fromList [ Array.sub (y, 0) * Array.sub (y, 0) ]
      val () = checkError "rk45 blow-up at t=1" (underflowNear 1.0)
                 (go (square, 0.0, 2.0, 0.1, 1E~6))
      val () = checkApproxTol 1E~3 "rk45 up to t=.9 of the same problem"
                 (10.0, finalComp 0 (go (square, 0.0, 0.9, 0.1, 1E~8) ()))
      val () = checkError "rk45 NaN field" (nonFinite 0.0)
                 (go (fn _ => Array.fromList [Math.sqrt ~1.0], 0.0, 1.0, 0.1, 1E~6))

      (* A square root of a negative number in a stage of a long trial step
         is no error if smaller steps avoid it: y' = -2 sqrt y, y = (1 - t)^2. *)
      val () = checkApproxTol 1E~5 "rk45 recovers from a non-finite trial step"
                 (0.01, finalComp 0
                    (go (fn (_, y) => Array.fromList [~2.0 * Math.sqrt (Array.sub (y, 0))],
                         0.0, 0.9, 5.0, 1E~8) ()))

      fun increasing ((t, _) :: (rest as (u, _) :: _)) = t < u andalso increasing rest
        | increasing _ = true
      val tiny = go (decay, 1.0, 2.0, 1E~20, 1E~6) ()
      val () = Harness.check "rk45 tiny first step still advances" (increasing tiny)
      val () = checkApproxTol 1E~12 "rk45 tiny first step reaches t1" (2.0, finalTime tiny)
      val () = checkApproxTol 1E~9 "rk45 tol far below rounding error"
                 (Math.exp (~2.0), finalComp 0 (go (decay, 0.0, 2.0, 0.1, 1E~30) ()))
      (* Poly/ML 5.9.2 reads 2.220446049250313E~16, once the constant here, as half. *)
      val () = Harness.check "rk45 smallest step from t = 1 is 16 * 2^-52"
                 (case tiny of
                      _ :: (t, _) :: _ => Real.== (t, 1.0 + 16.0 / 4503599627370496.0)
                    | _ => false)
    in
      ()
    end
end
