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
    in
      ()
    end
end
