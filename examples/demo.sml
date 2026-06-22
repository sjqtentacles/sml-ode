(* sml-ode demo (`make example`)

   Integrates the classic Lorenz attractor

       x' = sigma (y - x)
       y' = x (rho - z) - y
       z' = x y - beta z

   with the canonical chaotic parameters (sigma = 10, rho = 28, beta = 8/3)
   from the initial state (1, 1, 1), using the fixed-step 4th-order Runge-Kutta
   integrator.  It then renders the butterfly-shaped (x, z) projection of the
   trajectory to assets/lorenz.png via the vendored sml-plot.

   The whole pipeline uses only exact +,-,*,/ arithmetic (no transcendentals),
   so the trajectory -- and therefore the PNG -- is byte-identical run to run
   and across MLton and Poly/ML.  Printed reals always carry a decimal point
   (via Real.fmt) so the textual report is byte-identical too. *)

structure O = Ode

(* Real formatting that always includes a decimal point (byte-identical across
   compilers). *)
fun fmt k x = Real.fmt (StringCvt.FIX (SOME k)) x
fun line s = print (s ^ "\n")

(* --- Lorenz system --- *)
val sigma = 10.0
val rho   = 28.0
val beta  = 8.0 / 3.0

fun lorenz (_ : real, s : real array) =
  let
    val x = Array.sub (s, 0)
    val y = Array.sub (s, 1)
    val z = Array.sub (s, 2)
  in
    Array.fromList
      [ sigma * (y - x)
      , x * (rho - z) - y
      , x * y - beta * z ]
  end

val t0 = 0.0
val t1 = 40.0
val h  = 0.005
val y0 = Array.fromList [1.0, 1.0, 1.0]

val traj = O.rk4 { f = lorenz, y0 = y0, t0 = t0, t1 = t1, h = h }

(* (x, z) projection -- the iconic two-lobed "butterfly". *)
val xz =
  List.map (fn (_, s) => (Array.sub (s, 0), Array.sub (s, 2))) traj

val (xf, yf, zf) =
  let val (_, s) = List.last traj
  in (Array.sub (s, 0), Array.sub (s, 1), Array.sub (s, 2)) end

val () = line "=== sml-ode demo ============================================="
val () = line ""
val () = line "Lorenz attractor  (sigma = 10, rho = 28, beta = 8/3)"
val () = line ("  integrator   = rk4 (fixed step)")
val () = line ("  t0, t1, h    = " ^ fmt 1 t0 ^ ", " ^ fmt 1 t1 ^ ", " ^ fmt 3 h)
val () = line ("  samples      = " ^ Int.toString (List.length traj))
val () = line ("  final state  = (" ^ fmt 6 xf ^ ", " ^ fmt 6 yf ^ ", " ^ fmt 6 zf ^ ")")
val () = line ""

val chart : Plot.chart =
  { width  = 800, height = 600
  , series = [ Plot.Line xz ]
  , title  = "sml-ode: Lorenz attractor (x-z projection, rk4)"
  , axes   = { xlabel = "x", ylabel = "z", grid = true }
  , legend = false }

val () =
  let val os = BinIO.openOut "assets/lorenz.png"
  in
    BinIO.output (os, Image.encodePng (Plot.render chart));
    BinIO.closeOut os;
    line "wrote assets/lorenz.png"
  end

val () = line "============================================================="
