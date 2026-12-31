# Validation-only FMKS interval cache optimization

This changes the internal branch-aware diagnostic from #57, not the native
transfer runtime. The optional validation bindings remain disabled by
default.

- Cache the same outward pi/2, pi/4 and 49 quadrant intervals; static
  initialization first checks strict IEEE-754 mode, so a failed attempt
  under another fenv cannot poison a process-wide cache.
- Cache the mathematical theta endpoint intervals within a fixed immutable
  FMKS Context.
- Factor the existing radial and azimuth interval operations and reuse
  the exact component formulas for grid event refinement. Candidate
  inventory still admits a **full** coordinate box before refinement.
  Component-only evaluation is not a general inverse or coefficient-route
  oracle; sigma/route checks still use full boxes. Both full/partial
  evaluations share the work budget; repeated identical partial requests
  reuse cached results.

The native CTest includes the prior mathematical interval, branch and
coefficient controls and a deterministic independent 14,400-event
comparison: 3,600 each radial/polar/azimuth/branch, spins 0,+0.9375,
-0.9375, manufactured dense paths, bitwise identical interval endpoints
and derivatives against full-box evaluation. The negative-T branch
inputs specifically exercise the admitted principal branch component;
a positive-T branch fault rejects. Identical cached calls do not advance
the evaluation counter. Wrong-rounding first initialization rejects and
can be retried in strict mode; full-box failures and component work
exhaustion remain fail-closed.

## Fixed external path replay

The exact guarded optimized optional binding was replayed on the same
three independent selected dense paths with the fixed snapshot SHA from
#57. All terminal times, dense segment counts, grid hits (axis/kind/index,
full interval endpoints and uniqueness), sigma candidate windows and
unresolved lists are exactly equal in the numerical JSON records to the recorded
prior branch-aware replay. No unresolved windows were introduced.
Evaluation counts are allowed to differ because the new counter records
both lightweight component and full evaluations. Summary and exact source
and report hashes are in
`validation/python/fixtures/m87-fmks-optimization-summary.json`.

## Historical exploratory whole-image evidence

Separately, the pre-initialization-guard v9 research whole-ray binary
with the same projected component arithmetic was exercised on the fixed
16×16 training image (all 256 rays at both controls). There were zero
rejected rays and zero stop mismatches relative to the earlier v6
exploratory image. The coarser/finer maximum ODE steps were 8/4 instead
of 2/1; this is a combined optimization and numerical step-control
comparison, not an isolated cache benchmark. Source relative L1 differences
were 1.8082e-10 and 1.7580e-10; tau L1 1.8030e-10 and 1.6247e-10.
The largest relative pixel difference was 1.0581e-8. There were 347
unique principal branch events per control, no possible branch events.
Observed median paired elapsed time, using the cumulative second-control
time in each ray record, was 8.5704s vs 11.0378s; cloud contention was
uncontrolled and no general performance claim is made. Both full
reports are SHA-identified in the summary fixture.

This whole-image observation concerns exploratory prior binaries and
larger-step controls, **not** a current production engine or evidence of
classification of all native rounded coefficients. The guarded current
helper has independently reproduced the selected actual interval inventories.
Whole-ray integration is tracked separately; no full-image qualification
for a new whole-ray diagnostic, cutoff handling, observational fit,
or closure of #51 is claimed here.
