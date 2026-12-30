# Representative exact-SANE path diagnostics (M2 research candidate)

Status: **research only; no production change or image validation.** The
goal is to test whether the very small local thermal upper bound at the
first native rejected SANE cell can justify skipping arbitrary unsupported
ray states. The answer from representative paths is **not yet**.

## Reproducible setup

- Exact upstream CC0 HDF5 DOI 10.7910/DVN/XZECPF, file 12137142;
  302010648 bytes, SHA256
  c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537,
  time 4501.677840911209 M, MKS [288,128,128,8], spin .9375.
  Reassembled and independently hashed the actual original bytes; the
  previous native portable format is a distinct 827731857-byte ASCII
  representation with SHA256
  70dc83bff869d94acc7b0f418eabfed69f71897bdbb4167ece4ead87bdcb3e45
  (converter validation/polarized_benchmark/convert_sane.py).
- Independent optional Python Cartesian Kerr-Schild Hamiltonian,
  SciPy DOP853 dense ray, and physical original HDF5 GRMHD interpolation.
  Camera r10000M, 163deg, phi0, static, 230 GHz, M=6.2e9 M_sun,
  M_unit=1.672e26g, Rlow=Rhigh=3, sigma cut1, r_emit1000M,
  r_stop=r_plus+1e-4M, r_escape10000.01M, lam_max40000M.
  Same 2x2 camera-plane coordinates ±11.0425M from the prior failed
  native attempt, plus (0,0) and ±4M cardinal controls. These are actual
  rays in the exact snapshot, **not the native polarized solver's exact
  accepted-step partition**. No polarization coefficients passed to a
  transfer integrator, no fake output, no production guard disabled.
- Geometry max_step8M, rtol1e-10/atol1e-12. Split at resolved emitting
  boundary roots and sample every dense subinterval at max widths
  8,4,2,1,.5M; tighten geometry to max_step4M, rtol1e-12/atol1e-14
  on two controls. Capture five rays, escape four, maximum normalized
  null residual 7.89e-11; tighter controls ~1e-13. All in-medium samples
  assigned a base class; none with unclassified fluid reconstruction.
  Explicit declared sigma mask remains a separate model selection.
- For every off-domain point, classify all native exclusion flags and
  independently evaluate analytic thermal emissivity/absorptivity
  envelope only where its classical nondegenerate domain applies.
  Form sample sums in physical comoving length
  ds = d(lambda_geom)*r_g*nu_em/nu_obs,
  observer source factor g^3=(nu_obs/nu_em)^3.
  Report sums of pointwise envelope times midpoint width, **not a
  certified upper bound on a continuous interval integral**.
- For eligible high-harmonic research states (Theta .001–10,
  R=nu/nu_c 1e6–1e12, .1<=|cos|<=.95, sine>=.3, X>=20, classical
  and weak dispersion), evaluate the analytic high-frequency Faraday
  asymptote, explicitly exclude axis/low-X guards. Independently
  integrate five contour/cutoff variants of direct susceptibility on
  the top three terms by |rho_Q|ds and |rho_V|ds per finest ray,
  deduplicating samples. This is influential-point accuracy evidence,
  not a verified continuous coefficient domain.
- Report absolute Q/V Faraday depth as sums of magnitudes, separately
  signed rho_V bookkeeping from the same subset. These are not net
  polarization rotation or EVPA: Q conversion direction rotates with
  the projected magnetic field and transfer matrices generally do not
  commute. Rotativity is not a thermal emission term.

Run from repository root with optional reference packages (h5py, SciPy,
NumPy) and PYTHONPATH=validation/python:

```sh
python validation/tools/sane_path_diagnostics.py ORIGINAL.h5 report.json --raw-gzip samples.jsonl.gz
python validation/tools/sane_path_refinement.py ORIGINAL.h5 targeted.json
python validation/tools/sane_path_summary.py report.json targeted.json samples.jsonl.gz summary.json
```

The executed base report initially recorded unsigned depth at each
mesh; signed rho_V on .5M was exactly recovered from the stored raw
samples. The candidate now records signed depth for every mesh.
Actual calculation and proof of the bookkeeping partition are recorded
in summary; the full original/raw reports remain outside Git.

## Numerical results and failed controls

At .5M, 26765 in-medium samples: 22961 off-domain, 2163 provisional
native-admitted, 1641 declared sigma mask. Among off-domain, 17089 have
a pointwise thermal envelope plus sampled high-harmonic Faraday
research; 5080 have a point envelope but unresolved Faraday; 792 have
no thermal bound. Summed comoving lengths across these nine different
rays are respectively 6.6413e18, 3.3244e18 and 4.7225e17 cm. Missing
domain flags overlap: 484 R>1e13 (up to 4.02766e14, Theta .02461–.1070);
305 |cos|<.01 (R as low as 45734.25), 5 |cos|>.99; six hot Theta
107.287–135.165 at r≈1.428–1.469M, R≈57710–151782. Native near-axis
guard flagged eleven points; no low-X sample in these nine rays does
not resolve the known low-X sign defect elsewhere. Do not relax either
guard. 317 off-domain pointwise interval envelopes exceed the prior
ipole mean-image intensity scale, 246 exceed tau=1; these are loose
upper envelopes, NOT estimates of actual source/opacity.

The prior independent ipole image flux/FOV yields mean intensity scale
7.977191486874336e-6 CGS. This is a comparison scale only, not an
independent corresponding pixel. Candidate high-harmonic subset
sample sums (natural logs j_obs*ds, alpha*ds) and Faraday depths:

| Ray | log j_obs ds sum | log alpha ds sum | abs rho_Q ds | abs rho_V ds | signed rho_V ds |
|---|---:|---:|---:|---:|---:|
| 2x2_0_0 | -162.627 | -154.366 | 1.74614e-6 | .161041 | .161041 |
| 2x2_0_1 | -161.264 | -153.016 | 1.70019e-6 | .219491 | .219491 |
| 2x2_1_0 | -3.61523 | 3.82384 | 4.80369e-6 | .007807 | -.001920 |
| 2x2_1_1 | -4.68327 | 2.66905 | 7.05932e-6 | .018380 | .018380 |
| center | -105.590 | -96.697 | 5.06599e-7 | .012663 | .012663 |
| east4 | -106.024 | -97.125 | 5.10139e-7 | .011686 | .011686 |
| west4 | -106.643 | -97.739 | 5.01667e-7 | .013928 | .013928 |
| north4 | -141.184 | -132.983 | 4.93224e-7 | .020589 | .020589 |
| south4 | -73.2208 | -64.7578 | 5.07697e-7 | .006937 | .006937 |

Even where thermal envelopes are tiny, absolute Faraday depths are
not zero. The two lower-quadrant candidate envelopes do not establish
negligibility: j_obs sum envelopes approximately .0269 and .00925
CGS (thousands of times the mean intensity scale); tau envelopes
~45.8 and ~14.4. The actual underlying coefficients need not be that
large. The broader available off-domain point envelopes are larger
and omit 792 unbounded states entirely.

There is a separate path-resolution failure. Lower-quadrant 1->.5M
absolute rho_V sums changed by 166% and 1173%, respectively, when
narrow eligible high-Faraday contributions appeared near pericenter.
The predeclared follow-up uses .25M global width, inner caps
.125/.0625/.03125M where a dense interval endpoint/midpoint is <50M,
and on both rays repeats the finest with tighter geometry:

| Ray | .25 global abs V | .125 inner abs V | .0625 inner abs V | .03125 inner abs V | tighter geometry abs V | signed V, tight |
|---|---:|---:|---:|---:|---:|---:|
| 2x2_1_0 | .002939 | .005202 | .003823 | .005373 | .005772 | .0001062 |
| 2x2_1_1 | .001443 | .003445 | .003035 | .004565 | .004170 | .004170 |

These targeted sequences still fail quadrature convergence; class
boundaries and narrow contributions need explicit resolution, despite
excellent geometric null residuals. Record failures rather than pick
the apparently convenient mesh. All 54 influential direct contour
probes (46 base, eight targeted) individually converge in five variants
to maximum relative change 7.17e-10, with measured maxima of local
asymptote discrepancy 8.82e-5 Q and 3.24e-7 V. These are local
coefficient checks, not path convergence or full image verification.

## What is needed for a defensible whole-ray bound

In observer-scaled Stokes variables let true transport satisfy
S'=j-KS and candidate Sa'=ja-Ka Sa. For passive absorption/dichroism
(alpha_I>=norm(alpha_Q,U,V)), symmetric attenuation is nonnegative;
Faraday propagation is antisymmetric. Variation of constants in a
consistent transported screen gives

||S(L)-Sa(L)|| <= ||S(0)-Sa(0)|| +
  integral[||j-ja|| + ||K-Ka||*||Sa||] ds.

The emission cone gives ||delta j_obs||<=sqrt(2) g^3 j_I_bound for
omitted emission; omitted passive absorption/dichroism has operator
norm <=2 alpha_I_bound. If Faraday is omitted or approximated its
coefficient error must be accounted for separately, in the same
transported basis. Candidate Stokes intensity also needs a path bound.
The proof does not authorize replacing unresolved plasma by vacuum.

For actual GRMHD ray subintervals the missing pieces are rigorous/range
validated bounds over interpolated primitive/geometry/redshift and
screen rotation (not a midpoint grid); explicit resolution of masks,
pitch/temperature/model-domain transitions and narrow features;
validated high-frequency extension to the actual R beyond 1e13 and
near-axis/equatorial and hotter states; low-X sign-correct conversion;
and independently validated whole-ray transfer with a frozen intensity
error budget and matched ipole image/reference. The complete native
SANE image remains unsupported. #28–30 stay open; M3 stays gated.
