# Native optically thick thin-disk independent comparison

Frozen setup: Prather et al. 2023 (arXiv:2303.12004), pinned ipole
7f7a482cf91125aeeeb9c431485bba680e8941d7; 80x80, spin .99, mass 10 M_sun,
inclination 75 degrees, radius 10000 M, field 40 M, disk outer radius
100 M, 0.1 L_Edd/c^2, 1 keV, color factor 1.8, distance .05 pc.
The native solver uses exact annular crossing, vacuum screen transport,
Page-Thorne radial integral, and the attributed Chandrasekhar table.
Comparison runs as development CI without a snapshot dependency.

Actual Windows installed-artifact evaluation of PR #34 at source
merge-test revision 85fa10e57ad9db9740914453ed0c81526c7bed87:
artifact SHA256 ec64e8e8c24a0019dcc83f8f135e2806eab2d9d0731ca37995db9afdc794ad06.
Pinned ipole output SHA256 56bde067be609c05c3d973c57185e40ca677fa39113680bc3ab366018b8d9afd.
Both native renders capture 87 rays, hit disk 6313, all pixels finite,
physical Stokes cones, V exactly zero. Step 50 -> 25 and tolerances
1e-11/1e-13 -> 5e-12/5e-14, no change in terminal classification.

| Metric | GRITE (fine) | ipole pinned |
|---|---:|---:|
| Flux Jy | 6841680.74694 | 6876988.10779 |
| Net linear polarization % | 2.3277802 | 2.3192576 |
| Net EVPA deg (N=0) | 88.0189006 | 87.9548602 |
| Intensity-weighted mean LP % | 2.5035852 | 2.4999535 |
| Net circular polarization % | 0 | 0 |

Flux differs by -0.5134%, not a claimed observational fit. Image L2 residual
norm relative to the ipole I norm is I=.00643911, Q=.00017758,
U=.00023471, V=0. Relative to each component's own norm, I=.00643911,
Q=.00910484, U=.02883295; relative V is undefined because V is zero.
Native step-convergence L2 / fine I: I=1.0844e-11, Q=1.4502e-13,
U=1.6513e-13, V=0. The workflow checks a numerical regression
convergence bound of 1e-6 but does not impose a post-hoc reference-fit
pass threshold. The raw data and frozen numerical report are retained
in the CI artifact and `validation/polarized_benchmark/thin-disc-comparison-80.json`.

Coordinate mapping is determined from ipole's pinned model_geodesics.c
and model_tetrads.c, not a visually selected flip: (i,j,Stokes) to
row-major (j descending,i ascending,Stokes). To convert the native horizontal
screen into the N=0 EVPA convention, negate Q and U together, leave V.
Native and ipole intensities use independently declared CGS constants
and solid angles, no free scale. The camera implementation is static
in GRITE versus normal-observer in ipole, and exact annular roots versus
ipole's step-local crossing; these differences and discretization can
contribute to the residual. Neither was adjusted to fit this result.

The initial runs correctly rejected transported-screen drift and near-ISCO
quadrature failure instead of returning black pixels. Vacuum rays with
known capture/escape events and screen drift are reclassified independently
with the original eight-dimensional Hamiltonian solver, matching the same
terminal event, no disc encounter, and bounded null error. No emitting or
unresolved path is converted into a black pixel. ISCO derivative is
analytically factored; radial quadrature is in log radius.

This is one cross-code verification case, **not** observational validation
or evidence that the GRMHD coefficient domain is correct. The SANE
benchmark, cold material, and full EHT polarized benchmark criteria
remain unresolved in #28/#29/#30.
