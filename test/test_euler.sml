(* test_euler.sml -- forward Euler against the analytic exponential decay.

   For y' = -y with y(0) = 1 the exact solution is y(t) = e^(-t).  Euler is
   only first order, so with a fine step h = 1e-4 the global error at t = 2 is
   ~ e^(-2) * 2 * h/2 ~ 1.4e-5; a 1e-3 tolerance is comfortable while still
   pinning correctness.  We also check the structural contract: the trajectory
   starts exactly at (t0, y0) and contains the expected number of grid points. *)

structure EulerTests =
struct
  open Support
  structure O = Ode

  fun run () =
    let
      val () = Harness.section "euler: structural contract"

      val traj = O.euler { f = decay, y0 = Array.fromList [1.0]
                         , t0 = 0.0, t1 = 1.0, h = 0.25 }
      (* steps of 0.25 over [0,1] -> samples at 0, .25, .5, .75, 1.0 = 5 *)
      val () = Harness.checkInt "euler [0,1] h=.25 has 5 samples"
                 (5, List.length traj)
      val () = checkApprox "euler first sample time = t0" (0.0, finalTime [hd traj])
      val () = checkApprox "euler first sample state = y0"
                 (1.0, finalComp 0 [hd traj])
      val () = checkApprox "euler last sample time = t1" (1.0, finalTime traj)

      val () = Harness.section "euler: exponential decay vs analytic e^-t"

      val fine = O.euler { f = decay, y0 = Array.fromList [1.0]
                        , t0 = 0.0, t1 = 2.0, h = 1E~4 }
      val approxE2 = finalComp 0 fine
      val exactE2 = Math.exp (~2.0)
      val () = checkApproxTol 1E~3 "euler y(2) ~ e^-2" (exactE2, approxE2)

      (* Euler converges: halving h roughly halves the error (first order). *)
      val e1 = Real.abs (finalComp 0
                 (O.euler { f = decay, y0 = Array.fromList [1.0]
                          , t0 = 0.0, t1 = 1.0, h = 1E~2 }) - Math.exp (~1.0))
      val e2 = Real.abs (finalComp 0
                 (O.euler { f = decay, y0 = Array.fromList [1.0]
                          , t0 = 0.0, t1 = 1.0, h = 5E~3 }) - Math.exp (~1.0))
      (* first-order: ratio e1/e2 ~ 2; allow a generous window *)
      val () = Harness.check "euler error ~halves when h halves"
                 (e2 > 0.0 andalso e1 / e2 > 1.7 andalso e1 / e2 < 2.3)

      val () = Harness.section "fixed grid: ends at or before t1"

      fun grid integrate (t0, t1, h) =
        integrate { f = decay, y0 = Array.fromList [1.0], t0 = t0, t1 = t1, h = h }
      fun checkGrid name integrate args (count, last) =
        let val traj = grid integrate args
        in
          Harness.checkInt (name ^ ": samples") (count, List.length traj);
          checkApproxTol 1E~9 (name ^ ": last time") (last, finalTime traj)
        end
      val () = checkGrid "euler [0,1] h=.4" O.euler (0.0, 1.0, 0.4) (3, 0.8)
      val () = checkGrid "rk4 [0,1] h=.4" O.rk4 (0.0, 1.0, 0.4) (3, 0.8)
      val () = checkGrid "rk4 [0,1] h=.6" O.rk4 (0.0, 1.0, 0.6) (2, 0.6)
      val () = checkGrid "step longer than the interval" O.rk4 (0.0, 0.5, 1.0) (1, 0.0)
      val () = checkGrid "backwards [1,0] h=-.4" O.rk4 (1.0, 0.0, ~0.4) (3, 0.2)
      val () = checkGrid "step away from t1" O.rk4 (1.0, 0.0, 0.1) (1, 1.0)
      val () = checkGrid "empty interval" O.rk4 (1.0, 1.0, 0.1) (1, 1.0)
      (* ratios that round to just below a whole number keep their last point *)
      val () = checkGrid "rk4 [0,.3] h=.1" O.rk4 (0.0, 0.3, 0.1) (4, 0.3)
      val () = checkGrid "rk4 [0,1] h=1/3" O.rk4 (0.0, 1.0, 1.0 / 3.0) (4, 1.0)
      val () = checkGrid "rk4 at a large t0" O.rk4
                 (1000000.0, 1000000.01, 0.001) (11, 1000000.01)

      val () = Harness.section "fixed grid: errors"

      fun badStep h (O.BadStep b) = Real.== (b, h) orelse (Real.isNan b andalso Real.isNan h)
        | badStep _ _ = false
      fun nonFinite t (O.NonFinite b) = Real.== (b, t)
        | nonFinite _ _ = false
      val () = checkError "euler h=0" (badStep 0.0) (fn () => grid O.euler (0.0, 1.0, 0.0))
      val () = checkError "rk4 h=nan" (badStep nan) (fn () => grid O.rk4 (0.0, 1.0, nan))
      val () = checkError "rk4 h=inf" (badStep inf) (fn () => grid O.rk4 (0.0, 1.0, inf))
      val () = checkError "rk4 t1=inf" (nonFinite inf) (fn () => grid O.rk4 (0.0, inf, 0.1))
      fun nanAfter1 (t, _ : real array) = Array.fromList [if t > 1.25 then nan else 1.0]
      fun run integrate =
        fn () => integrate { f = nanAfter1, y0 = Array.fromList [0.0]
                           , t0 = 0.0, t1 = 3.0, h = 0.5 }
      val () = checkError "euler NaN slope" (nonFinite 1.5) (run O.euler)
      val () = checkError "rk4 NaN slope" (nonFinite 1.0) (run O.rk4)
    in
      ()
    end
end
