# Scalar transfer at GRMHD mask and interpolation transitions

Research step for #51, distinct from the corrected affine cutoff representability
bug #16 and emitting-radius issue #46. No changes to production scalar or
polarized transfer, sigma mask, thermal coefficients, tolerance or acceptance
thresholds. The three selected diagnostic pixels are not a whole image.

Frozen experiment: official MAD +0.94 (actual spin .9375) frame 05500,
SHA256 `970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10`.
M=6.5e9 solar masses, 163 degree camera, m-unit 3e25 g, R_high=10, R_low=1,
sigma_cut=1, gamma_e=4/3, gamma_p=5/3, 227.0707 GHz, 24M FOV, 64x64
native pixels; original geodesic tolerances rtol1e-8, atol1e-10, tau-cut25.
No observational data used in this ray diagnostic.

The native 1/2/4/8/16/32/64/128/256 midpoint ladder oscillates;
the 256-substep ray intensity still differs from a segmented independent
SciPy DOP853 transfer integration by about 4.45e-5, -1.81e-4, -5.01e-5
relative on (35,24), (22,24), (32,32), respectively. All these rays have
tau<0.46. The optical-depth cutoff cannot explain the error.

Raw independently reconstructed GRMHD magnetization confirms all 16
nontrivial sampled material boundaries cross sigma=1. The two failed
very-small local embedded-quadrature panels on the second ray cross
trilinear interpolation cell centre indices 83 and 85 on native axis 1.
All admitted local states in these diagnostics use the scalar approximate
thermal fit; no table-route switch was found. Mask-only splitting leaves
an apparent quadrature error floor. Splitting both material and stencil
transitions substantially improves the result.

Exploratory positive embedded quadrature using explicitly supplied sampled
material and stencil transitions, relative indicator 1e-6, panel cap 4M:

| Pixel (row,col) | Stencil roots | Relative I difference vs independent DOP853 | Relative tau difference |
|---|---:|---:|---:|
| (35,24) | 118 | -8.15e-10 | -2.18e-8 |
| (22,24) | 440 | +9.30e-10 | -1.91e-9 |
| (32,32) | 80 | +4.21e-8 | +5.27e-10 |

The independent DOP853 solver itself is a convergence reference, not exact
truth; a single numerical divide warning on the (22,24) solver is retained
in its report. Agreement after separating interpolation kinks does not
certify a full ray or continuous root isolation; nested sample meshes can
both miss a narrow interval. Embedded local errors are indicators, not
rigorous error enclosures. The new `scalar_transfer_quadrature.py` research
helper integrates positive scalar maps on supplied boundaries, including
vacuum panels, and uses a global error indicator. Its synthetic tests check
constant slabs, smooth source/opacity, explicit narrow disjoint slabs,
specified derivative kinks and invalid/budget rejection. The optional
`mad_scalar_stencil_diagnostics.py` runner replays the pinned external
snapshot and independent reference; it requires the exact compiled engine
revision as a CLI input and SHA-checks the HDF5.

The scientific acceptance work for #51 remains: reliable native path
transition discovery (grazing, double crossings and periodic seams),
fail-closed error reporting, tau-cut event interactions, independent full
image and fit convergence at fixed physics. A narrow interval with no
sample inside it must never be assumed vacuum by this diagnostic.

The packaged independent GRITE-reference runner subsequently reproduced all
three rays from the pinned HDF5 and corrected native revision
`a006095c3b22a8c85a4d9cbf9d91df6c28046392`. With **all** supplied intervals
(including vacuum) integrated by the reusable helper, maximum observed
relative discrepancies to its independent ODE reference across both panel
caps and two indicator tolerances were 6.11e-8 (I) and 1.03e-7 (tau).
All 16 sampled sigma crossings and 118/440/80 stencil counts agreed with the
initial diagnosis; normalized null residual <=2.33e-11. This recorded
diagnostic output is in
`validation/python/fixtures/mad-scalar-stencil-diagnostics.json`.
The fixture test checks recorded observations and schema, not a rerun of the
external HDF5 or an acceptance gate for the full astrophysical simulation.

A code-review control found a separate embedded-rule failure: for a constant
slab with optical depth 10,000, both unsplit Gauss rules missed the attenuated
source near the boundary. The research helper now requires estimated panel
optical depth <=1 before accepting the embedded indicator and weights local
source indicators by preceding attenuation. The analytic thick slab
(`j=1, alpha=10000, length=1`) now gives source 1e-4 and tau 10000; too-small
panel budget fails explicitly. Seven tests passed, including the new control.
The three-ray external fixture was regenerated after this correction and
retains the observed error limits above. The cap is a sampled indicator,
not a certified bound on an unseen opacity spike.
