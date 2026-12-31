# Known positive emitting-radius boundaries in scalar transfer

Related #46 and #51. Scalar transfer previously sampled an entire uniform
subinterval at its midpoint. If a ray entered and exited the emitting sphere
between samples, yet the midpoint was outside, the interval was discarded.
Even a simple entry could bias a subsequently clipped optical-depth cutoff.

The scalar native and independent Python transfer now split accepted dense
segments at all resolved roots of the known positive r_emit surface before
midpoint quadrature and before optical-depth clipping. Uniform substep
positions remain present; extra cuts are streamed, not a replacement for
the requested substep count. Captures, escapes and the existing local
affine cutoff refinement retain their ordering. If capture truncates a
dense segment, an unresolved region can be excluded only if it is proven
strictly beyond the retained endpoint. At the camera sphere the
escape predicate requires outward motion before declaring escape in the
initial near-surface interval; a tiny incoming root must not terminate
the ray prematurely. Inputs with a nonpositive/nonfinite emitting radius
are rejected explicitly.

The internal native helper is the outward-rounded Bernstein enclosure from
#53, with a cheap conservative dense recurrence bound for far segments. If
a candidate cannot be enclosed, an exact bounded-integer dyadic sign
fallback may resolve it only under a proven strict monotone derivative.
Each identified root bracket is refined by exact dyadic signs on the
mathematical dense polynomial; unresolved or indistinguishable crossings
fail rather than falling back to sampling. Conversion from normalized
parameter to affine binary64 is still rounded; this is not a claim to
certify the geodesic integration error. The independent Python solver uses
Fraction power polynomials and exact rational Bernstein subdivision instead
of the native interval/limb algorithm. A local panel's material side is
defined by the mathematical dense polynomial rather than rounded radius
near an ambiguous boundary.

Controls:
- Flat constant emitting sphere r=10, j=alpha=10^6; observers at radii
  100, 1000, 1234.567 and substeps 1,2,4,8,16,32. Known optical-depth cutoff
  at r=9.99997 and source 1-exp(-30). Earlier scalar core failed 11 of 18
  cutoff-location checks, despite correct optical depth.
- Tiny analytic grazing chord (impact=9.99999995, half-chord computed
  stably), independent linear optically thin source and constant absorbing
  source. Earlier core missed the entire chord for all five substep counts.
- Outgoing ray from r=5 across the same boundary, expected path length 5.
- Incoming ray starting one binary64 ULP outside a coincident camera/
  emitter/escape sphere; do not falsely stop as an escape.
- Native dyadic signs compared to exact Fraction oracle for the frozen
  actual three camera endpoint cases and 128 generated inputs of varied
  exponents; 150 total signs, plus 3 monotonicity-certified brackets.
  The independent local extended 522-case sign audit also passed.
  Actual initial roots on fixed MAD rays (35,24),(22,24),(32,32) are
  near normalized u=2.1929e-13,2.1929e-13,1.8568e-13. The prior interval
  only method correctly refused these. The exact sign fallback encloses
  all in width 2^-50.

This change is not general adaptive material/stencil quadrature: sigma
masks, polar/azimuthal grid crossing isolation, coefficient-routing
transitions and image-resolution convergence remain distinct. No
observations, fitting targets, transfer opacity gates, or physical model
domains changed.

The production candidate was exercised against the fixed training MAD
frame 05500 (original snapshot SHA256
970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10):
a full 64x64 image at n_sub=1 and 4 reproduced all 4,096 native intensity
and optical-depth pixels bit for bit against the existing c2e09ca baseline.
This is evidence that the r_emit defect is real but is not the cause of the
remaining resolution discrepancy for that particular fixed frame. The
separate #51 material/stencil quadrature investigation remains open.
