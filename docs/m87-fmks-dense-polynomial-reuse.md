# Reuse immutable FMKS dense-segment polynomials

Validation-only follow-up for #51 after #60. The opt-in whole-ray diagnostic
already constructs seven outward-rounded dense polynomials per retained
DOP853 segment. Each subsequent point-route fallback and transition-window
coefficient envelope used to reconstruct those same seven polynomials from the
same immutable dense coefficients. Keep the originally constructed arrays
indexed by segment and pass a const reference to the unchanged certificate.
Retain the IEEE rounding/subnormal guard on every retrieval. A missing
segment, duplicate insertion, or empty array rejects, and the same cache is
never used to store event locations, boxes, sampled coefficients or results.

No production routing, physics, tolerances, event/root logic, work budgets,
quadrature order, or counters change. Memory grows with the number of
retained dense segments (seven eight-coefficient interval vectors plus
container overhead, approximately 1.1 kB per segment on this build). The
largest segment count among the fixed selected controls below is 2,054
(approximately 2.2 MB of polynomial storage, excluding allocator overhead).

## Actual fixed control parity

All results below use the existing immutable local training snapshot
`970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10`,
and the same drivers/camera parameters and controls as #60. No observations,
fit, holdout data, or full-image replay are used here.

Baseline source merge `ca0afb3314817545411a4e1ef9e497d79544a70c` and
binding SHA-256
`d2a9ca2ecec91aa3b9c1ad6bb69b0b2e8054df07770be6e08fce41d9b443f67d`.
The isolated strict GNU 14.2.0 Release candidate binding SHA-256 is
`2e32a6b3f08060c530e71b9184ec481fc4031f2955ab53971bff21fdf586e715`;
the changed header SHA-256 is
`208064a06320f97914e9eeac29326df189ac1d312702e1fc005aaa0c7f75a999`.

| Control set | #60 raw report SHA-256 | Candidate raw report SHA-256 | Common canonical JSON SHA-256 (elapsed removed) |
|---|---|---|---|
| Selected 3 rays × 4 controls | `783a423490d725ed23e054a8fe7d47898f69a86b2701a56df7e8df9c59e89cc5` | `0777b304bf613605ac89958813fdcf0197b86884d553bf8bed18f6e212dca5cf` | `ef26c9d70a784e622923844a8432330c21a57a506f5fd2c8bcb5d69b0dc17b9c` |
| Previously rejecting 32×32 pixel (3,26), 2 controls | `9a3c8c5d00647b3c7ccadd48d68019011141fb10f3ca42caede8d0e78bba42c5` | `b2267bdf2674d89349723b96956c3aa4191b53a95330f5bc536a72b4e3c5bbf6` | `6b7ecf50d7155e49f66e45a43f97550e5c93ac4eb7f1ccc5e3e15d3fb666a8c2` |

Both complete control sets pass, with every report field other than elapsed
time exactly equal, including all numerical values and operation counters.
Reproduce on baseline and candidate opt-in bindings from separate checkouts:

```sh
PYTHONPATH=validation/python python validation/tools/replay_fmks_adaptive_rays.py \
  /path/to/torus.out0.05500.h5 selected12.json --workers 1
PYTHONPATH=validation/python python validation/tools/replay_fmks_sigma_budget.py \
  /path/to/torus.out0.05500.h5 pair.json
```

For each report pair, remove only `elapsed` from each ray's result records,
then compare `json.dumps(report,sort_keys=True,separators=(',',':'),
allow_nan=False).encode()` exactly (including signed zeros and integer/float
representations). The report top-level metadata is also included. This is not
a convergence or physical accuracy claim beyond the existing #60 scope.

Each point-route check and window-bound segment corresponds to one
formerly redundant seven-polynomial construction. Therefore the unchanged
`native_point_checks + native_emission_point_checks + window_bound_segments`
count gives 32,124 avoided constructions across selected12 (range 137–7,016,
median 2,171), plus 5,037 across the pair (range 1,931–3,106).

A small isolated cost proxy repeated the seven-component construction
using the three captured position coefficients in
`validation/python/fixtures/m87-fmks-sigma-budget-summary.json`,
`prior_failure.y` and `prior_failure.F`, cyclically for components 0–6
(the captured momentum coefficients are not available in that fixture).
Each of three trials measured process CPU time over 5,000 constructions,
versus reading the same previously constructed array with
`require_ieee()` at each reuse. The compiler flags were
`-O3 -std=c++20 -ffp-contract=off -fno-fast-math`.
Checksums of the selected interval endpoint bit patterns were exactly equal.
Construction costs 144.36, 41.70 and 43.51 µs per seven-component array;
guarded reuse 0.010–0.011 µs. The shared host was under compute load; the
spread is reported, not treated as an end-to-end benchmark. Multiplying the
median construction cost by the observed median count suggests about
0.095 CPU seconds avoided per selected control, not a measured ray runtime
improvement. Do not compare elapsed fields from runs under different load.

## Automated controls

The manufactured whole-ray CTest independently reconstructs dense
coefficients and compares interval endpoint bit patterns, including repeated
non-monotone accesses across separate segments; it rejects missing, duplicate,
empty entries and lookup in FE_UPWARD and restores the floating environment.
The existing analytic ray, interval, independent fixture and sigma-budget
regressions remain unchanged. Locally both focused CTests and seven focused
Python fixture tests passed.
