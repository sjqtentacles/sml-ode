(* ode.sig

   Numerical integrators for systems of first-order ordinary differential
   equations  y'(t) = f(t, y),  with the state  y  represented as a `real
   array` (a vector in R^n).  Three explicit methods are provided:

     - `euler` : the forward (explicit) Euler method, first order, fixed step.
     - `rk4`   : the classic four-stage Runge-Kutta method, fourth order,
                 fixed step.
     - `rk45`  : the Dormand-Prince embedded RK4(5) pair with adaptive
                 step-size control governed by an absolute error tolerance.

   Each integrator takes a record describing the field `f`, the initial state
   `y0` at time `t0`, the final time `t1`, and a step `h` (for `rk4`/`euler`
   this is the fixed step; for `rk45` it is the initial step guess).  They
   return the integrated trajectory as a list of `(t, y)` samples, oldest
   first, beginning with the initial `(t0, y0)` and ending at (or as close as
   the chosen steps allow to) `t1`.

   The methods are pure: `f` is called only with freshly built argument
   vectors and the integrators never mutate the caller's arrays.  No FFI,
   randomness, or wall-clock is used, so given the same field every run is
   reproducible; `rk45`'s step controller uses `Math.pow` only to size steps
   and never affects the returned values' correctness.

   All comparisons against analytic solutions in the test-suite go through an
   explicit epsilon, because `Real` arithmetic is inexact and its textual form
   differs between compilers. *)

signature ODE =
sig
  (* A state vector y in R^n. *)
  type vec = real array

  (* The right-hand side f(t, y) of the system y' = f(t, y).  It receives the
     current time and state and returns y' as a fresh vector of the same
     length; it must not mutate its argument. *)
  type field = real * vec -> vec

  (* Raised, as `Error`, when no meaningful trajectory exists:
       BadStep h        `h` is zero or NaN (also: infinite for `euler`/`rk4`,
                        negative for `rk45`)
       BadTolerance tol `tol` is not above zero
       StepUnderflow t  `rk45` cannot meet `tol` at time t with any step it can
                        represent: a singular solution, or a `tol` below the
                        rounding error of the state
       NonFinite t      the step from time t gives a NaN or an infinity (in
                        `rk45`, however small the step), or `t` is itself a
                        non-finite `t0` or `t1` *)
  datatype error = BadStep of real | BadTolerance of real
                 | StepUnderflow of real | NonFinite of real
  exception Error of error

  (* Forward Euler, fixed step.  Produces samples at t0, t0+h, ..., up to the
     last grid point at or before t1 (within rounding error):
     y_{n+1} = y_n + h * f(t_n, y_n).  A negative `h` integrates backwards. *)
  val euler : { f : field, y0 : vec, t0 : real, t1 : real, h : real }
              -> (real * vec) list

  (* Classic 4th-order Runge-Kutta, fixed step.  Same grid as `euler`. *)
  val rk4   : { f : field, y0 : vec, t0 : real, t1 : real, h : real }
              -> (real * vec) list

  (* Dormand-Prince adaptive RK4(5).  `h` is the initial step guess and `tol`
     the per-step absolute error tolerance (infinity norm of the embedded
     4th/5th-order difference).  Steps grow and shrink to keep the local error
     under `tol`; the trajectory lands exactly on t1. *)
  val rk45  : { f : field, y0 : vec, t0 : real, t1 : real, h : real, tol : real }
              -> (real * vec) list
end
