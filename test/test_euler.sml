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
    in
      ()
    end
end
