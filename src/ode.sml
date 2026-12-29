(* ode.sml -- explicit ODE integrators over `real array` state vectors.

   `euler` and `rk4` march on a fixed grid; `rk45` is the Dormand-Prince
   embedded RK4(5) pair with adaptive step control.  All arithmetic builds
   fresh vectors, so the caller's arrays and the field's outputs are never
   mutated. *)

structure Ode :> ODE =
struct
  type vec = real array
  type field = real * vec -> vec

  datatype error = BadStep of real | BadTolerance of real
                 | StepUnderflow of real | NonFinite of real
  exception Error of error

  (* --- small vector helpers (all allocate a fresh result) --- *)

  (* y + s * a, elementwise (an axpy). *)
  fun axpy (s, a, y) =
    Array.tabulate (Array.length y, fn i =>
      Array.sub (y, i) + s * Array.sub (a, i))

  (* y + h * sum_j (coef_j * k_j), the affine combination used to form a
     Runge-Kutta stage / output from a list of (coefficient, slope) pairs. *)
  fun combine (y, h, pairs) =
    Array.tabulate (Array.length y, fn i =>
      Array.sub (y, i)
      + h * List.foldl (fn ((c, k), acc) => acc + c * Array.sub (k, i)) 0.0 pairs)

  fun allFinite v = Array.all Real.isFinite v

  fun checkTimes (t0, t1) =
    if not (Real.isFinite t0) then raise Error (NonFinite t0)
    else if not (Real.isFinite t1) then raise Error (NonFinite t1)
    else ()

  (* Spacing of the reals near 1.0. *)
  val epsilon = 1.0 / 4503599627370496.0

  (* --- fixed-step driver shared by euler and rk4 --- *)

  (* Number of whole steps of size h that fit in [t0, t1]; 0 if h points away
     from t1.  The ratio is rounded down, after adding a slack that covers its
     own rounding error, so that float drift never drops a grid point. *)
  fun stepCount (t0, t1, h) =
    let
      val r = (t1 - t0) / h
      val slack = 1E~9 + 4.0 * epsilon * ((Real.abs t0 + Real.abs t1) / Real.abs h)
    in
      if r <= 0.0 then 0 else Real.floor (r + Real.min (slack, 0.5))
    end

  (* `step (f, t, y, h)` advances one fixed step from (t, y).  Times are
     emitted as t0 + i*h. *)
  fun fixed step { f, y0, t0, t1, h } =
    let
      val () = checkTimes (t0, t1)
      val () = if Real.isFinite h andalso Real.!= (h, 0.0) then ()
               else raise Error (BadStep h)
      val n = stepCount (t0, t1, h)
      fun loop (i, y, acc) =
        let
          val t = t0 + real i * h
          val acc = (t, y) :: acc
        in
          if i >= n then List.rev acc
          else
            let val y' = step (f, t, y, h)
            in
              if allFinite y' then loop (i + 1, y', acc)
              else raise Error (NonFinite t)
            end
        end
    in
      loop (0, y0, [])
    end

  fun eulerStep (f, t, y, h) = axpy (h, f (t, y), y)

  fun rk4Step (f, t, y, h) =
    let
      val h2 = h * 0.5
      val k1 = f (t, y)
      val k2 = f (t + h2, axpy (h2, k1, y))
      val k3 = f (t + h2, axpy (h2, k2, y))
      val k4 = f (t + h, axpy (h, k3, y))
    in
      Array.tabulate (Array.length y, fn i =>
        Array.sub (y, i)
        + (h / 6.0) * (Array.sub (k1, i) + 2.0 * Array.sub (k2, i)
                       + 2.0 * Array.sub (k3, i) + Array.sub (k4, i)))
    end

  fun euler args = fixed eulerStep args
  fun rk4 args = fixed rk4Step args

  (* --- Dormand-Prince RK4(5) adaptive step --- *)

  (* Butcher tableau nodes. *)
  val c2 = 1.0 / 5.0
  val c3 = 3.0 / 10.0
  val c4 = 4.0 / 5.0
  val c5 = 8.0 / 9.0

  (* One trial step of size h from (t, y).  Returns the 5th-order solution and
     the infinity norm of its difference from the embedded 4th-order solution
     (the local-error estimate), or NONE if either has a component that is not
     finite.  (Real.max skips a NaN, so the norm alone would hide it.) *)
  fun dpStep (f, t, y, h) =
    let
      val k1 = f (t, y)
      val k2 = f (t + c2 * h, combine (y, h, [(1.0/5.0, k1)]))
      val k3 = f (t + c3 * h, combine (y, h, [(3.0/40.0, k1), (9.0/40.0, k2)]))
      val k4 = f (t + c4 * h, combine (y, h,
                 [(44.0/45.0, k1), (~56.0/15.0, k2), (32.0/9.0, k3)]))
      val k5 = f (t + c5 * h, combine (y, h,
                 [(19372.0/6561.0, k1), (~25360.0/2187.0, k2),
                  (64448.0/6561.0, k3), (~212.0/729.0, k4)]))
      val k6 = f (t + h, combine (y, h,
                 [(9017.0/3168.0, k1), (~355.0/33.0, k2), (46732.0/5247.0, k3),
                  (49.0/176.0, k4), (~5103.0/18656.0, k5)]))
      (* 5th-order solution (also the FSAL stage input). *)
      val y5 = combine (y, h,
                 [(35.0/384.0, k1), (500.0/1113.0, k3), (125.0/192.0, k4),
                  (~2187.0/6784.0, k5), (11.0/84.0, k6)])
      val k7 = f (t + h, y5)
      (* 4th-order solution. *)
      val y4 = combine (y, h,
                 [(5179.0/57600.0, k1), (7571.0/16695.0, k3), (393.0/640.0, k4),
                  (~92097.0/339200.0, k5), (187.0/2100.0, k6), (1.0/40.0, k7)])
      val n = Array.length y
      fun err (i, m) =
        if i >= n then m
        else err (i + 1, Real.max (m, Real.abs (Array.sub (y5, i) - Array.sub (y4, i))))
    in
      if allFinite y5 andalso allFinite y4 then SOME (y5, err (0, 0.0)) else NONE
    end

  fun rk45 { f, y0, t0, t1, h, tol } =
    let
      val () = checkTimes (t0, t1)
      val () = if h > 0.0 then () else raise Error (BadStep h)
      val () = if tol > 0.0 then () else raise Error (BadTolerance tol)

      val safety = 0.9
      val minScale = 0.2
      val maxScale = 5.0
      val tiny = 1E~30

      (* Smallest step taken from t, a few times the spacing of the reals there
         so that t + h > t.  Only the last step, cut to end at t1, may be
         smaller.  A step this small that is rejected cannot be retried. *)
      fun hMin t = Real.max (16.0 * epsilon * Real.abs t, 1E~300)

      (* an error of exactly 0.0 must grow the step, however small tol is *)
      fun scaleFor e =
        if e > 0.0 then safety * Math.pow (tol / e, 0.2) else maxScale

      fun loop (t, y, h, acc) =
        if t >= t1 - tiny then List.rev acc
        else
          let
            (* never step past t1 *)
            val h = if t + h > t1 then t1 - t else h
            fun retry (scale, why) =
              if h <= hMin t then raise Error (why t)
              else loop (t, y, Real.max (hMin t, h * scale), acc)
          in
            case dpStep (f, t, y, h) of
                NONE => retry (minScale, NonFinite)
              | SOME (y5, e) =>
                  if e <= tol then
                    let
                      val t' = t + h
                      (* land exactly on t1 to avoid a tiny trailing step *)
                      val t' = if t' >= t1 - tiny then t1 else t'
                      val hNext = h * Real.max (minScale, Real.min (maxScale, scaleFor e))
                    in
                      loop (t', y5, Real.max (hMin t', hNext), (t', y5) :: acc)
                    end
                  else retry (Real.max (minScale, scaleFor e), StepUnderflow)
          end
    in
      loop (t0, y0, Real.max (hMin t0, h), [(t0, y0)])
    end
end
