# Historical proposal: univariate critical points and Newton

Historical design snapshot. The author subsequently authorized autonomous
completion of Phase I. Its core interfaces are now implemented, together with
concavity/inflection and numerical limit analysis. Current function help,
README and STATUS.md supersede the signatures/approval notes below.
Multivariable optimization, constraints, global-optimum guarantees and
integration remain outside this phase.

## Legacy review (version 1.0.5 source, commit 3a826de)

- R/newton_raphson_anim.R: reusable Newton recurrence, optional supplied df,
  iteration table, tangent/x-intercept animation, moving points and playback.
  Replace the fixed-step derivative with vc_derivative when df is absent.
  Calculation currently requires Plotly. Initial residual is not checked:
  for x^2 starting at 0 with df=2*x the loop leaves converged=FALSE.
  Running that case also failed during single-frame animation construction
  in the installed Plotly version, so no result was returned. Exact zero-slope
  comparison alone does not diagnose near-zero slopes or unreliable numerical
  derivatives. The terminal animation frame substitutes x_current as x_next
  even when no such Newton step was computed. Preserve the visual idea, not
  that invented terminal step. Nonfinite evaluations, cycles, stagnation and
  termination reasons need explicit handling.
- R/newton_raphson2d.R is a two-variable system solver, reserved for Phase III.
  Its initial-residual check and iteration bookkeeping are useful patterns;
  its Jacobian solver is not a univariate root algorithm to port wholesale.
- R/critical_points_2d.R and R/critical_points_nd.R search by minimizing squared
  gradient norm from multiple starts, merge candidates, and classify numerical
  Hessian eigenvalues. Retain candidate residual checks, duplicate merging
  and the separation of search/classification concepts. There is no dedicated
  documented univariate extrema finder. The nd interface documents n>=3;
  accepting smaller dimensions incidentally is not a univariate API contract.
- Do not copy unconstrained multi-start optim or label near-zero curvature
  as a proved flat point. In the nd code, clipping optimized coordinates while
  retaining the old objective value can invalidate the gradient residual;
  recompute at any modified candidate. Random-start global RNG effects and
  silent optimizer status loss should not be carried into a deterministic scan.
- lagrange_check addresses equality-constrained multivariable conditions;
  preserve it for Phase III rather than extending this assignment to it.

## Proposed public signatures

```r
vc_critical_points(f, interval, n = 201L, h = NULL,
                   x_tol = 1e-8, slope_tol = 1e-6, max_iter = 100L)
vc_classify_critical(f, x0, radius = NULL, h = NULL, h2 = NULL,
                     atol = 1e-8, rtol = 1e-4)
vc_newton(f, x0, df = NULL, h = NULL, max_iter = 50L,
           f_tol = 1e-8, x_tol = 1e-8, derivative_tol = 1e-12)
vc_plot_critical_points(result, f, ...)
vc_plot_newton(result, f, animate = TRUE, ...)
```

Calculation returns plain lists/data frames, without graphics dependencies.
All functions accept scalar, nonvectorized deterministic f. Plot arguments
follow existing xlim/n/colors/title/xlab/ylab conventions. Tolerances refer to
numerical units; users must scale their problem. No hidden method switching.
Direct calls and native pipes remain natural:

```r
f |> vc_critical_points(interval = c(-2, 2)) |> vc_plot_critical_points(f = f)
g |> vc_newton(x0 = 1) |> vc_plot_newton(f = g)
```

## Search and classification contract

Search a finite interval deterministically. Use vc_derivative for derivative
samples, split known gaps, bracket sign changes on segments assumed continuous, and refine
with safeguarded interval root search. Also inspect small derivative residuals
and local minima of |f'| for even-multiplicity stationary points. Refine these
candidates, then reevaluate actual residuals and merge by x_tol. No search
claims completeness or proves continuity; no sign change must be mistaken
for absence of roots.

Return points (x, value, derivative, kind, classification, evidence, status),
flat_intervals, separately labeled boundary_samples, scan and diagnostics.
Possible nonsmooth/flat regions are numerical flags, not established facts.
Sampling cannot discover every cusp, discontinuity or narrow extremum.

The standalone classifier and search share one internal classifier. Use
stable direct second differences (the Taylor engine) only at plausible
stationary points; nonzero curvature gives conditional minimum/maximum
classification under the stated smoothness assumptions. If curvature is near
zero, compare derivative signs at multiple neighborhood radii. Return
inconclusive when evidence is missing, unstable, conflicting or a plateau is
possible. Never call x^3 a saddle in one dimension or infer a flat function
from f'' approximately zero. Keep not_extremum separate from an inflection
claim. All labels are numerical candidates, with the criterion and assumptions.

Known design constraint: vc_derivative's side-agreement flag can fail at smooth
stationary points. Preserve full diagnostics; do not discard every such point
or silently weaken the approved engine. Distinguish stable slope estimates,
neighbor sign evidence and that conservative flag. This treatment requires
author review with x^2, -x^2, x^3, x^4, abs(x), constants and discontinuities.

## Newton and graphical contract

Use x_next = x - f(x)/df(x). Validate supplied df; otherwise retain complete
vc_derivative diagnostics. Check the initial residual before requesting a
slope, so an initial numerical root is accepted even if its derivative is zero.
After an update, convergence requires acceptable residual and relative step
(or an exactly zero computed residual). A small step alone is stagnation,
not success. f_tol controls residual, x_tol scales by max(1,abs(x_next));
derivative_tol is an explicit absolute safety threshold, not a proof of safety.

Return estimate, converged, status and iterations (n, x, fx, dfx, step,
residual, derivative_status), plus any rejected trial and diagnostics.
Statuses distinguish convergence, max_iter, derivative_too_small,
derivative_unreliable, nonfinite_evaluation, stagnation and detected cycles.
Detection cannot identify every cycle or prove mathematical convergence.
No implicit damping, bisection fallback or multiplicity correction is proposed.

Critical-point graphics show the function, derivative samples, candidate
markers, neighborhoods and evidence. Newton graphics show genuine computed
steps, tangents, x-intercepts and residual history, with animation controls;
a terminal frame never fabricates a next iterate. Graphics consume results
without running the solver again. The former per-function approval requirement was superseded by module-level authorization.
