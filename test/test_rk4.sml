(* test_rk4.sml -- classic RK4: high accuracy, 4th-order convergence, and
   (approximate) energy conservation for the harmonic oscillator.

   1. Exponential decay y' = -y is matched to e^(-t) to a tight tolerance even
      with a coarse step, because RK4 is fourth order.
   2. Fourth-order convergence: halving the step cuts the global error by a
      factor near 2^4 = 16.  We assert the measured ratio lands in a wide band
      around 16 (away from both the constant-order regime breaking down and
      the rounding floor).
   3. The oscillator y'' = -y conserves energy E = 1/2(p^2+v^2); over many
      periods RK4 keeps E within a small tolerance of its initial value. *)

structure Rk4Tests =
struct
  open Support
  structure O = Ode

  val pi = 3.14159265358979323846

  fun run () =
    let
      val () = Harness.section "rk4: exponential decay vs analytic e^-t"

      val traj = O.rk4 { f = decay, y0 = Array.fromList [1.0]
                       , t0 = 0.0, t1 = 2.0, h = 0.1 }
      val () = checkApproxTol 1E~6 "rk4 y(2) ~ e^-2"
                 (Math.exp (~2.0), finalComp 0 traj)
      val () = checkApprox "rk4 last sample time = t1" (2.0, finalTime traj)

      val () = Harness.section "rk4: fourth-order convergence (halving h ~ /16)"

      fun errAt h =
        Real.abs (finalComp 0
          (O.rk4 { f = decay, y0 = Array.fromList [1.0]
                 , t0 = 0.0, t1 = 4.0, h = h }) - Math.exp (~4.0))
      val eCoarse = errAt 0.5
      val eFine = errAt 0.25
      val ratio = eCoarse / eFine
      val () = Harness.check "rk4 error ratio ~16 when h halves"
                 (eFine > 0.0 andalso ratio > 12.0 andalso ratio < 20.0)

      val () = Harness.section "rk4: harmonic-oscillator energy conservation"

      (* y0 = (p,v) = (1,0); E0 = 0.5.  Integrate ~10 periods. *)
      val osc = O.rk4 { f = oscillator, y0 = Array.fromList [1.0, 0.0]
                      , t0 = 0.0, t1 = 20.0 * pi, h = 1E~2 }
      val e0 = 0.5
      val eEnd = energy (finalState osc)
      val () = checkApproxTol 1E~3 "rk4 energy conserved over 10 periods"
                 (e0, eEnd)
      (* and the state has come back near its start after whole periods *)
      val () = checkApproxTol 1E~2 "rk4 oscillator returns near p=1"
                 (1.0, finalComp 0 osc)
    in
      ()
    end
end
