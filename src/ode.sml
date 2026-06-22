(* ode.sml -- explicit ODE integrators over `real array` state vectors.

   `euler` and `rk4` march on a fixed grid; `rk45` is the Dormand-Prince
   embedded RK4(5) pair with adaptive step control.  All arithmetic builds
   fresh vectors, so the caller's arrays and the field's outputs are never
   mutated. *)

structure Ode :> ODE =
struct
  type vec = real array
  type field = real * vec -> vec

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

  (* --- fixed-step driver shared by euler and rk4 --- *)

  (* `step (f, t, y, h)` advances one fixed step from (t, y).  We compute the
     number of whole steps from the rounded ratio so accumulated float drift
     never adds or drops a grid point, and we emit times as t0 + i*h. *)
  fun fixed step { f, y0, t0, t1, h } =
    let
      val n0 = Real.floor ((t1 - t0) / h + 0.5)
      val n = if n0 < 0 then 0 else n0
      fun loop (i, y, acc) =
        let
          val t = t0 + real i * h
          val acc = (t, y) :: acc
        in
          if i >= n then List.rev acc
          else loop (i + 1, step (f, t, y, h), acc)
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
     (the local-error estimate). *)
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
      (y5, err (0, 0.0))
    end

  fun rk45 { f, y0, t0, t1, h, tol } =
    let
      val safety = 0.9
      val minScale = 0.2
      val maxScale = 5.0
      val tiny = 1E~30
      (* smallest step we will ever force-accept, to guarantee termination *)
      val hFloor = (Real.abs t0 + Real.abs t1 + 1.0) * 1E~13

      fun scaleFor e = safety * Math.pow (tol / Real.max (e, tiny), 0.2)

      fun loop (t, y, h, acc) =
        if t >= t1 - tiny then List.rev acc
        else
          let
            (* never step past t1 *)
            val h = if t + h > t1 then t1 - t else h
            val (y5, e) = dpStep (f, t, y, h)
          in
            if e <= tol orelse h <= hFloor then
              let
                val t' = t + h
                (* land exactly on t1 to avoid a tiny trailing step *)
                val t' = if t' >= t1 - tiny then t1 else t'
                val hNext = h * Real.max (minScale, Real.min (maxScale, scaleFor e))
              in
                loop (t', y5, hNext, (t', y5) :: acc)
              end
            else
              let val hNext = h * Real.max (minScale, scaleFor e)
              in loop (t, y, hNext, acc) end
          end
    in
      loop (t0, y0, h, [(t0, y0)])
    end
end
