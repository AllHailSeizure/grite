# M3 slow-light reference plan (planning only)

Related to [#38](https://github.com/AllHailSeizure/grite/issues/38). M2 #28–30
must pass before M3 implementation. These are pre-candidate conventions and
manufactured controls, not a GRMHD result or a verified M3 capability. The
compatible real snapshot sequence and cross-code convergence/error budget
remain unfrozen; #38 remains open.

## Time and spatial identity

At [GRITE e80cad10](https://github.com/AllHailSeizure/grite/tree/e80cad10a6804eea1f10f396075298989fb42c9f),
the native Hamiltonian state carries Cartesian ingoing Kerr–Schild coordinate
time `T` ([state](../include/simularity/hamiltonian.hpp)),
the camera has an explicit KS event ([camera](../include/simularity/camera.hpp)),
and the existing MKS/FMKS spatial map scales positions by geometry.M, with
unit time component in its **dimensionless, same-mass** chart Jacobians
([mapping](../src/grmhd.cpp)). The reference snapshot loader reads the HDF5
`t` or `header/t` but does not yet require a time coordinate
([loader](../validation/python/grite_reference/transfer/grmhd/hdf5.py)).
Do not treat the optional stored scalar as verified time metadata.

For the initial same-grid, same-physics MKS/FMKS domain, require evidence
that each input timestamp is the same ingoing KS time in units of GM/c³,
with a common origin. With geometry mass parameter M_geo>0, observer event
T_o and explicitly chosen epoch t_o in the dump units, define

    t_dump(event) = t_o + (T_event - T_o) / M_geo

only for those compatible time charts. A mass scale of 1 is the ordinary
dimensionless setup; scale test M_geo=2 must give the same dimensionless
delay when geometry and events are scaled consistently. The physical
seconds-per-M is GM_phys/c³, not M_unit (the fluid mass normalization).
If observer proper-time cadence is desired later, map it through a declared
worldline into T_o; do not silently equate it with KS or Boyer–Lindquist
time. A common time-origin translation must preserve the answer. Preserve
relative ray times and reject timestamps that cannot distinguish adjacent
samples rather than silently rounding them together. A real dataset must
establish the coordinate convention from its own source/header.

Require strictly increasing finite times, exactly pinned source hashes,
compatible spacetime/grid/coordinate parameters, primitive ordering,
periodic azimuth, units, electron prescription, masks and unaltered
coefficient domains. Determine temporal coverage over every potentially
material ray interval and the actual dense events, not just camera times,
endpoints or cells already found to emit. Only independently established
vacuum may be excluded. Missing coverage is a rejection, not temporal
wrapping, clamping, extrapolation, fast-light fallback or vacuum. Split at
snapshot boundaries and independently resolve temporal discontinuities.
No time-resolved use of an unsampled compactified asymptotic tail.

## Predeclared manufactured fixtures

Use fixed oriented screen and physical future photon momentum while
tracing backward, as in [existing M2 transfer](polarized-transfer.md).
These fixtures bypass the physical coefficient fit only as manufactured
mathematical tests; that is not permission to bypass it in real plasma.
Use explicit synthetic dimensionless units below: c=1, s measured in
unit length, emissivity per unit length, Stokes in a common intensity unit.
An implementation with cgs coefficients must convert all lengths and
coefficients consistently (for unit length r_g, multiply normalized
coefficients by 1/r_g). No instrument or observation.

### A: flat-spacetime, retarded emission and coverage

A slab along a backward distance l from a static observer, 0<=l<=L. No
absorption or polarization, zero incoming intensity at the rear.
j_I(t)=1+0.2t. Since t=T_o-l,

    I_slow = integral_0^L (1 + 0.2*(T_o-l)) dl
           = (1+0.2*T_o)*L - 0.1*L²
    I_fast = (1+0.2*T_o)*L

| T_o | L | Exact slow I | Exact fast I | Required material time interval |
|---:|---:|---:|---:|---|
| 8 | 2 | 4.8 | 5.2 | [6,8] |
| 8 | 5 | 10.5 | 13.0 | [3,8] |
| 10 | 2 | 5.6 | 6.0 | [8,10] |
| 10 | 5 | 12.5 | 15.0 | [5,10] |

Freeze sample times [0,2,4,6,8,10,12] and independent refinements of the
sample cadence (1 and 0.5 units) and ray step (0.5,0.25,0.125 units)
without changing the physical case. Exact linear interpolation should
preserve the prescribed emissivity. Use constant j_I=2 as stationary
control (slow and fast both 2L). Keep the L=5,T_o=8 observation and
remove times <4: camera time is covered but [3,4) is not, so it must
reject. Test exact endpoints, one representable time outside coverage,
NaN, duplicates, out-of-order times and incompatible grid metadata.
No successful partial/stale image for rejected requests.

### B: coordinate-time propagation in curved spacetime

Schwarzschild, outgoing radial null ray between r_e=6M and r_o=20M
in the exterior, physical photon future-directed. In Schwarzschild
coordinates the outgoing radial delay is

    delta t_BL / M = 14 + 2 log(18/4)
                   = 17.00815479355254814675

In Cartesian ingoing KS time T=t_BL+2M log(r-2M)+constant, the same
outgoing event delay is

    delta T_KS / M = 14 + 4 log(18/4)
                   = 20.01630958710509629349

The future **ingoing** radial ray from 20M to 6M has delta T_KS/M=14.
Use both radial directions to distinguish sign and chart errors.
At T_o/M=50, outgoing emission occurs at T_e/M=29.98369041289490370651;
do not sample a BL delay or sample at observer time. Repeat with
M_geo=2, scaling r and T, and with a common additive epoch shift.
This follows from the radial Schwarzschild null condition and KS chart
transformation; compare against that closed form, not the native ray
integrator. Report finite-endpoint time, null residual and existing
ray convergence separately. The origin constant cancels in delays.

### C: causal polarized ordering and temporal interval ownership

In flat space take T_o=4, L=2, with l backward from the observer.
Rear boundary Stokes S=(1,0.6,0,0). Zero emissivity and absorption.
Set rho_V=pi/2 per unit length during t in [2,3), rho_Q=pi/2 during
t in [3,4]; the two opposite coefficients are zero. The radiation
travels through the far slab first, so positive rho_V rotates +Q
to +U, then positive rho_Q rotates +U to +V. Exact emerging vector
is (1,0,0,0.6). Reversed ordering gives (1,0,0.6,0), not the same.
Prescribe these piecewise constants as analytic time-segment controls,
split exactly at t=3; snapshot interpolation of a discontinuity is
not asserted. Check no rotation, repeated same state, reversed slab
order, and the common intensity/polarization norm. This is a
manufactured transfer ordering case, not an astrophysical coefficient test.

### Error reporting and initial budgets

Per the [M3 wiki plan](https://github.com/AllHailSeizure/grite/wiki/M3-Slow-light-time-dependent-transfer),
the analytical 1e-5 and image convergence 1e-3 targets are provisional
until independent reference qualification. For A–C use the existing
proposed analytic 1e-5 target against these exact values, with absolute
errors normalized by the frozen scales max(1,|I_exact|) for A, M_geo
for B and 1 intensity unit for C (including expected-zero Q/U/V).
Report maximum component residual and signed errors at each refinement;
separately require exact metadata/coverage rejection and exact repeated
snapshot endpoints, not averages that hide a failing control. No new
cross-code tolerance is assigned here. No GRITE candidate was run when
selecting the cases or evaluating the exact values.

## Cross-code reference: source audit, not yet a benchmark

[Prather et al. (2023)](https://arxiv.org/abs/2303.12004) is the M2
polarized benchmark, not a matched time sequence.
[RAPTOR I](https://arxiv.org/abs/1801.10452) remains a candidate source;
nothing in this plan assumes a universal fast/slow difference.

Inspected [ipole 7f7a482](https://github.com/AFD-Illinois/ipole/tree/7f7a482cf91125aeeeb9c431485bba680e8941d7)
(the same upstream commit used in the scalar benchmark). In its iharm
loader [time input](https://github.com/AFD-Illinois/ipole/blob/7f7a482cf91125aeeeb9c431485bba680e8941d7/model/iharm/model.c#L242-L258)
reads /t in the iharm v1 case. Its [time interpolation](https://github.com/AFD-Illinois/ipole/blob/7f7a482cf91125aeeeb9c431485bba680e8941d7/model/iharm/model.c#L397-L415)
linearly brackets successive dumps but clamps out-of-range weights;
KHARMA has [the same clamp](https://github.com/AFD-Illinois/ipole/blob/7f7a482cf91125aeeeb9c431485bba680e8941d7/model/kharma/model.c#L1727-L1744).
The [slow-light main loop](https://github.com/AFD-Illinois/ipole/blob/7f7a482cf91125aeeeb9c431485bba680e8941d7/src/main.c#L398-L433)
adds target camera time and 1e-5, and can shift event times to dataset
bounds. Its [iharm primitive interpolation/reconstruction](https://github.com/AFD-Illinois/ipole/blob/7f7a482cf91125aeeeb9c431485bba680e8941d7/model/iharm/model.c#L455-L492)
reconstructs four-vectors after temporal interpolation. These findings
make ipole potentially useful, but not an oracle for strict missing-time
rejection or exact event timestamps. The upstream [slow-light regression
issue #24](https://github.com/AFD-Illinois/ipole/issues/24) is open.
A later comparison must demonstrate no clipping/bound shifts in the
qualified time support (including account for the explicit 1e-5 time
offset), compare reconstruction/coefficients/basis and converge its own
reference before choosing a threshold. No silent change to GRITE behavior
to emulate reference code.

Still required: pin an actual compatible consecutive sequence with license,
per-file checksums, timestamp/coordinate/provenance manifest, independent
source/build configuration, matched ray/event and physical coefficients,
verified reference convergence and error budget before native candidate
results. No data download, real-grid simulation, fit, or implementation was
performed here. Do not close #38 or start #39–42 on the strength of this
planning artifact.
