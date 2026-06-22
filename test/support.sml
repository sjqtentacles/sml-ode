(* support.sml -- shared helpers for the sml-ode tests.

   Every quantity an integrator produces is floating point, so the suite
   compares against analytic solutions through an explicit epsilon (`approx`)
   rather than string or structural equality: `Real.toString` differs between
   MLton and Poly/ML, and a numerical method only matches the closed form up
   to its truncation/rounding error.  A tight `eps` (1e-12) pins exact
   algebraic identities (step counts, the first sample); method-accuracy
   checks pass their own, looser tolerances inline. *)

structure Support =
struct
  val eps = 1E~12

  fun approx (a, b) = Real.abs (a - b) <= eps
  fun approxTol tol (a, b) = Real.abs (a - b) <= tol

  fun checkApprox name (expected, actual) =
    Harness.check name (approx (expected, actual))

  fun checkApproxTol tol name (expected, actual) =
    Harness.check name (approxTol tol (expected, actual))

  (* Last sample of a trajectory. *)
  fun lastOf (xs : (real * real array) list) = List.last xs

  (* The state vector of the final sample. *)
  fun finalState traj = let val (_, y) = lastOf traj in y end

  (* The state component i of the final sample. *)
  fun finalComp i traj = Array.sub (finalState traj, i)

  (* Final time of a trajectory. *)
  fun finalTime traj = let val (t, _) = lastOf traj in t end

  (* Infinity norm of the difference of two equal-length vectors. *)
  fun vDiffInf (a, b) =
    let
      val n = Array.length a
      fun go (i, m) =
        if i >= n then m
        else go (i + 1, Real.max (m, Real.abs (Array.sub (a, i) - Array.sub (b, i))))
    in go (0, 0.0) end

  (* --- a couple of standard fields used across the suites --- *)

  (* y' = -y   (scalar exponential decay; analytic solution y0 * e^(-t)). *)
  fun decay (_ : real, y : real array) =
    Array.fromList [ ~(Array.sub (y, 0)) ]

  (* Simple harmonic oscillator y'' = -y as the system
        p' = v,  v' = -p
     whose energy E = 1/2 (p^2 + v^2) is conserved exactly. *)
  fun oscillator (_ : real, y : real array) =
    Array.fromList [ Array.sub (y, 1), ~(Array.sub (y, 0)) ]

  fun energy y = 0.5 * (Array.sub (y, 0) * Array.sub (y, 0)
                        + Array.sub (y, 1) * Array.sub (y, 1))
end
