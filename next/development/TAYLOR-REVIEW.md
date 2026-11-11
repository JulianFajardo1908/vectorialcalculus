# Taylor and reproducible visual-review delivery

## Numerical design
vc_taylor(f, x0, order=2, x=NULL, method, h, h2, atol, rtol, warn)
returns local-power coefficients, a vectorized polynomial, optional sampled
comparison and full numerical diagnostics. Order one drops the quadratic term.
The first derivative is the approved vc_derivative result without alteration.

For actual positive displacements a and b, use
2 * (((f(x0+b)-f(x0))/b) - ((f(x0)-f(x0-a))/a)) / (a+b).
This is a direct three-point second difference, exact for real quadratics in
exact arithmetic, with nominal O(h^2) truncation on an equally spaced smooth
stencil. It never differentiates an approximate derivative function.
Three scales h2, h2/2, h2/4 expose sensitivity; the finest result is retained.
Default h2 scales as epsilon^(1/4), distinct from the first-derivative step.
A separate roundoff scale indicator exposes unresolved cancellation. It is a
heuristic, not a certified bound or a proof that derivatives exist.

## Plot design
vc_plot_taylor(result, f, ...) samples without recalculating derivatives.
Top: function, polynomial, expansion point. Bottom: signed and absolute
sampled errors. Both share one x-axis and one range slider. Hover gives the
distance from x0 and sampled errors. Undefined evaluations are gaps/NA.

## Reproducible review
inst/examples/visual-validation.R checks the previous secant, tangent and
differential geometry against x^2 and sin, including negative/zero increments.
The script prefers the source next/ directory; installed fallback verifies
version >=2.0.0 and all expected exports. It returns named plots for RStudio's
Viewer. Optional repeated HTML exports use new asset directories instead of
deleting user files or suppressing filesystem warnings.

## Findings resolved during development
- Associated the Taylor range slider with the real shared data axis.
- Replaced lost Plotly matrix customdata with tested per-point hover text.
- Moved widget height out of deprecated layout(height=...) usage.
- Corrected initial test expectations: inherited conservative diagnostics
  can fail at smooth stationary points; finite huge stencils do not
  necessarily overflow. These cases retain explicit numerical limitations.
- Verified plot gaps using Plotly's actual behavior: leading unavailable
  samples are omitted, rather than necessarily retained as explicit NA rows.
- Made nested-source/installed-package script discovery reproducible.
- Repeated HTML export initially warned about existing dependency folders;
  fresh per-export assets resolved it, checked with warnings as errors.

The three approved R implementation files remain byte-equivalent to the
previous built archive after line-ending normalization. No optimization,
Newton, integral, multivariable or vector module was changed.
