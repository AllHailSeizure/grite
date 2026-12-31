# Restricted, opt-in FMKS whole-ray scalar diagnostic

This internal research target composes the existing bounded interval helpers
(#56–58) with the positive scalar-transfer maps (#55). It is not a new
production integrator or installed API, and does not close M87 #51. Default
native builds, CLI and ordinary Python adapter routing are unchanged.

## Scope and failure behavior

Only the restricted FMKS coordinate/grid assumptions in the interval controls
apply. Additionally the medium must be unit-mass, uncharged Kerr, thermal,
sigma cut 1, no kappa emission or sheath. The initial state must lie at the
outer emitting radius, with a static timelike observer, future-directed
momentum and backward camera-inward radial direction. Input admission checks
require binary64 round-to-nearest; camera radius residual <=64 epsilon times
max(1,r_obs), normalized null contraction <=256 epsilon (sum of absolute
scaled contraction terms as denominator), unit static-observer frequency
residual <=256 epsilon, and positive radial derivative greater than 64
epsilon times its absolute-term sum. These are numerical launch checks, not
bounds on subsequent geodesic error. All integration controls must be finite
and strictly positive. General moving-camera, arbitrary-grid and
polarized transfer support is not established by this target.

The native DOP853 dense path first reaches capture or escape; geodesic failure
rejects. The interval inventory isolates stencil knots and possible radial,
polar and principal azimuth domain transitions. Sigma candidate windows are
retained rather than assumed to contain unique roots. Newton contraction is
only attempted where the complete interval is in-domain and its derivative
is valid and excludes zero; Newton and bisection share a 48-level depth limit.
Unresolved grid or sigma boxes, invalid arithmetic and exhausted budgets reject.
A separate represented-polynomial emitting boundary contributes its bracket
and affine conversion padding. Near-coincident edges may be coalesced only
within the specified root tolerance, with the encompassing window retained.

Each coefficient-route region must satisfy a mathematical sufficient condition
for the approximate thermal fit or vacuum. Ambiguity in an in-grid stencil or
principal coordinate branch is handled with all possible mathematical
alternatives; invalid route enclosures and unresolved regions reject. Proven
subregion membership is inward-rounded in global affine time. Separate
outward-rounded transition windows are retained, unioned and bounded using
mathematical Leung emissivity and Planck absorption (see #57). The actual
rounded native coefficient classifier must say `approximate_fit` before its
thermal coefficients are evaluated. Grid/sigma vacuum is independently
reconstructed so a chart/vector failure returned as vacuum by the ordinary
fluid-state helper is not mistaken for a legitimate in-grid sigma mask.
Outside transition windows, conflicting emission/vacuum classification
rejects; mixed or uncovered subregions require numerical point consistency
checks. The existing mathematical upper bound does not enclose all rounded
native libm or approximate K2 errors, the native rounded coordinate/fmod
mapping, the exact physical geodesic, or arbitrary coefficient routes.

Positive maps are composed in affine order with estimated global quadrature
errors, not rigorous total-error bounds. The diagnostic computes the complete
transfer and **rejects** if tau plus its estimated error and mathematical
transition-window bound reaches 25. It does not implement tau cutoff,
truncate transfer, replace unsupported thermal states with vacuum, or change
the production integrator. Large-depth or optically thick cases therefore
remain outside scope. Neither numerical convergence nor the mathematical
transition-window bound proves the accuracy of physical plasma models or M87
observations.

## Controls and optional external replay

`grite_fmks_whole_ray_tests` is a standalone native CTest. The synthetic
Schwarzschild radial ray has an independent analytic terminal affine length
and static-camera covector. Tests include legitimate high-sigma vacuum,
positive hot thin transfer under two refinement controls, an affine scale
stress which rejects rather than crossing the optical-depth limit, and a
sigma crossing with impossibly narrow localization which exhausts the
subdivision limit. Python parity tests add finite malformed launches, 48
invalid/nonfinite controls and state slots, and admission of the actual fixed
camera's 259 launch states. These tests require no external data.

For actual data replay, follow the optional parity CI build procedure with
`-DGRITE_BUILD_PYTHON_BINDINGS=ON -DGRITE_BUILD_FMKS_DIAGNOSTICS=ON`; place
its extension into `validation/python/grite_reference/ks/` and run:

```sh
PYTHONPATH=validation/python python validation/tools/replay_fmks_adaptive_rays.py \
  /path/to/torus.out0.05500.h5 selected.json
PYTHONPATH=validation/python python validation/tools/replay_fmks_adaptive_rays.py \
  /path/to/torus.out0.05500.h5 full16.json --full16 --workers 4
```

The snapshot must have SHA-256
`970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10`;
there is no bundled or automatically downloaded raw simulation data. Default
one-worker mode is portable; the optional shared immutable grid worker mode
uses fork. The route and mathematical assumptions above are fixed, not a
configuration API. The primitive storage must remain immutable throughout each diagnostic call.
The Python validation-only binding retains the GIL (unlike production
rendering), but this does not stop already-running NumPy/native writes or
mutation through another alias. The caller must exclude all such concurrent
mutation; the standalone replay marks its locally loaded snapshot read-only
and shares it only across fork workers.

The camera is static at 1000M, inclination 163 degrees,
FOV 24M; spin 0.9375, mass 6.5e9 solar masses, frequency 227.0707 GHz,
mass unit 3.0000000000000013e25 g, R_high 10.000000000000002, R_low 1,
gamma_proton 5/3, gamma_electron 4/3. Three selected 64x64 zero-based rays
(35,24), (22,24), (32,32) have four numerical controls; the full16 replay
uses all 256 rays at two larger-step controls, root tolerances 1e-8/5e-9,
maximum scalar panel widths 8/4, scalar relative tolerances 1e-6/1e-7,
maximum ODE steps 8/4, ODE relative/absolute tolerances 1e-11/1e-13.
The report retains rejected rays and exits nonzero on rejection. Per-ray
elapsed times are cumulative from the start of the control loop, not
individual durations.

## Fixed training replay results and provenance

On the fixed 16x16 training frame, the guarded native arithmetic (including
static-camera validation and sigma depth limit) completed all 512 controls,
with zero rejected rays and zero stop mismatches. Every numerical and counter
field, excluding elapsed time, exactly matched the preceding v12 exploratory
reference. The two numerical controls differed by relative image L1
2.854179e-10 (source) and 2.766786e-10 (tau); maximum tau was 0.2662455.
Of 9,888,679 distinct coefficient samples summed over all controls, 8,421,902
were actual native approximate-fit classifications and 1,466,777 legitimate
native vacuum samples. There were 60,484 transition-window samples, 942,039
additional emitting point checks and 149,827 additional vacuum point checks.
There were 694 unique principal branch events and no merely possible principal
branch events. The 2,965 sigma windows are candidates, not unique roots.
The largest mathematical window-source-bound / source + window-tau-bound
indicator was 4.725082e-8, and the maximum window-tau-bound / tau ratio was
8.312559e-8. These are restricted mathematical indicators, not rigorous
native floating-point or total ray errors.

The final opt-in binding retains the GIL, and its replay marks the locally
loaded primitive storage read-only; the full guarded 16x16 replay was run
before these two non-arithmetic changes, with no concurrent snapshot writes.
After both changes, the exact final binding ran all twelve selected controls
and reproduced every numeric and counter result field of v12 exactly. The
historical v12 selected results differed from the independent DOP853
reference transfer by at most 6.099378e-8 (source) and 1.025220e-7 (tau).
The 259 final camera launch controls had zero measured radius error, maximum
normalized null residual 7.171025e-16, maximum static-frequency residual
4.440892e-16 and minimum inward ratio 0.9999999938182159.
No full16 replay on the final GIL-only binding edit is claimed.

Exact source and report hashes, counter totals and numerical metrics are
retained in `validation/python/fixtures/m87-fmks-whole-ray-summary.json`.
Full report SHA-256 `25e4778c6386f066b974b043151b57d39cace5a9ce1bc4efed5cf2ff79670d2f`;
final selected report SHA-256 `ad1983c82ac51eec2bbba7e7f859f67d27e0e209947dcacea10b5a13801cad10`.
These are fixed single-frame training-data reproducibility/convergence
results, not an independently calibrated M87 observation, spatial-image
convergence, a full thermal route certificate, or evidence of correct cutoff
placement. Production and #51 remain open.
