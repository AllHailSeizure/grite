# Separate FMKS grid-event and sigma-isolation work budgets

The opt-in whole-ray diagnostic introduced in #59 has independent grid-event
and sigma-event localization phases. The grid phase bounds its per-segment
coordinate/event evaluations to 20,000, while the sigma phase bounds its
recursive interval visits over a whole ray to 200,000 (with at most one
additional midpoint evaluation per visit) and the same 48-level subdivision
limit. These limits are unchanged. This is a validation-only fix; no
production routing, cutoff or physical assumptions change.

The original sigma recursion redundantly called `curve.box(lo,hi)` after
`sigma_interval::bound` had already evaluated the same coordinate box. That
lookup consumed the **grid** phase's evaluation allowance even though grid
inventory had successfully finished. The mathematical sigma result already
reports `outside`, `clipped`, `branch_possible` and `derivative_valid`; the
last excludes radial clipping and principal-branch ambiguity by construction.
The new internal `locate_sigma_windows` takes a const represented curve and
cannot access or mutate the budgeted grid cache. Newton contraction still
requires an in-domain, unclipped, branch-unambiguous valid derivative with
strict sign. Interval values, contraction/bisection order, depth and work
limits, route checks, and explicit candidate windows are otherwise unchanged.
The grid budget remains enforced for grid inventory, and the sigma budget
remains enforced independently. Neither is raised or reset.

## Discriminating controls

The manufactured Schwarzschild path is radial from r=4.8 to r=4.6 in a
constant-density, radial-field medium with an analytic sigma crossing
r=sqrt(22). Its grid inventory has no crossings. After inventory succeeds,
the test deliberately exhausts the remaining grid allowance; it then requires
sigma subdivision to retain a narrow window enclosing the analytic crossing
without advancing the grid counter. A direct uncached grid lookup still
rejects, and the exhausted independent sigma budget and an impossibly tight
sigma subdivision tolerance separately reject. Prior sampled high-precision
interval, coefficient, branch and clipped-domain controls still pass. In
particular an outside/clipped/branch-ambiguous interval is never a Newton
contraction proof over the original full interval.

## Actual fixed-training regression

The external fixed-SHA 32x32 frame first rejected zero-based pixel (3,26)
at its coarse control (maximum ODE step 8; all other parameters as #59).
The finer control already passed. An instrumented reproduction located the
exception in sigma localization of dense segment 126, affine start
963.18878326657989 and duration 3.8713547315915093. Grid-event inventory had
completed with just 74 evaluations, five hits and 12 cuts. The failure
occurred after 21,382 sigma visits within this segment when the duplicate
lookup reached 20,000 combined grid-cache evaluations (19,953 full boxes,
47 component boxes); the failing normalized interval was
[0.86049567392270254, 0.86547797128260595].

The represented path has a difficult material event, not a large grid-root
inventory. With the exact captured dense position polynomial, 257 point
interval probes were strictly nonzero (200 positive and 57 negative), and
two adjacent sampled sign changes occurred near u=.162 and .385. The point
value range was approximately [-2.654821e-6,9.274493e-5]. All 64 coarser
1/64-wide interval probes straddled zero. For example, the point interval
near u=.86328125 gives event 3.93217e-5, whereas [.859375,.875] contains the
wide interval [-.00172937,.00116994]. This finite probe inventory is evidence
of strong interval dependence/cancellation, **not** exhaustive root counting
or a new mathematical certificate. The native bounded algorithm must retain
all candidate windows and subdivide rather than replace them with a sign scan.

Replay against either the original or corrected opt-in binding (see #59 build
instructions):

```sh
PYTHONPATH=validation/python python validation/tools/replay_fmks_sigma_budget.py \
  /path/to/torus.out0.05500.h5 sigma-budget-pixel.json
```

This uses both original 32x32 controls without changing the snapshot, camera,
physics, ODE or quadrature tolerances. The driver writes the report even if a
control rejects, and exits nonzero on any rejection. No external raw data are
bundled. The previous 16x16/selected12 evidence remains historical; a larger
32x32 all-ray run is separately tracked and not claimed here.

The corrected pair passed both controls. The previously rejected coarse ray
returns source 2.6879057124419044e-6, tau .0012566884890526037 and escape
affine terminal 2004.4835166114997, with 33,188 whole-ray sigma visits (below
200,000), 11,202 actual grid-inventory evaluations and seven sigma candidate
windows. The fine result matches every preceding #59 numeric and counter
field apart from elapsed time. Relative coarse/fine differences are
3.73332e-11 source and 1.10430e-10 tau. All 12 preceding selected training
controls also match every numeric and counter field exactly. Full exact
source/report hashes, captured represented polynomial, counters and finite
probe provenance are in `validation/python/fixtures/m87-fmks-sigma-budget-summary.json`.
The correction does not mean all 32x32 controls necessarily pass, nor does
it make the sigma enclosure tighter or prove optical/observational accuracy.
