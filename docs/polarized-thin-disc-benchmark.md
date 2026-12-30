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
| Raw intensity-weighted mean LP % | 2.5035852 | 2.4999535 |
| Net circular polarization % | 0 | 0 |

The paper's Eq. 19 NMSE with ipole explicitly as denominator is
I=4.14622e-5, Q=8.28980e-5, U=8.31339e-4; V undefined (zero reference norm).
For the Eq. 14 resolution-sensitive mean LP, an explicit 20 microarcsecond
FWHM Gaussian (zero boundary, each code's declared angular pixel size)
gives 2.33113% for GRITE versus 2.32521% for pinned ipole. The published
ipole-IL Table 2 value is 2.3707%; we do not assert identical blur boundary
implementation or source revision in that historical table. Published
Table 2 flux range 6.6949e6–6.8699e6 Jy and net LP range 2.3224–2.3527%
contain the native results; comparator reads exact pinned modern reference
independently rather than treating the rounded paper table as pixel truth.

Flux differs by -0.5134%, not a claimed observational fit. Image L2 residual
norm relative to the ipole I norm is I=.00643911, Q=.00017758,
U=.00023471, V=0. Relative to each component's own norm, I=.00643911,
Q=.00910484, U=.02883295; relative V is undefined because V is zero.
Native step-convergence L2 / fine I: I=1.0844e-11, Q=1.4502e-13,
U=1.6513e-13, V=0. The workflow checks a numerical regression
convergence bound of 1e-6 but does not impose a post-hoc reference-fit
pass threshold. Future comparison CI runs retain raw data in their artifacts. The actual
Windows run's raw hashes and frozen numerical report are in `validation/polarized_benchmark/thin-disc-comparison-80.json`.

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


## Independently rendered SANE snapshot (native match still blocked)

The original public CC0 Harvard Dataverse archive (DOI 10.7910/DVN/XZECPF,
file 12137142, 302010648 bytes) was recovered from the previously
verified local source and transferred to the cloud computer. Exact
recombined SHA256 c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537.
The two failed external download CI runs remain failed; the independent
calculation was successfully run using the exact recovered archive.

Pinned unchanged ipole 7f7a482cf91125aeeeb9c431485bba680e8941d7,
MODEL=iharm, GCC -std=gnu99 -O3 -march=native -mtune=native -flto
-fopenmp -funroll-loops with Debian GSL/HDF5 development headers and
runtime libgsl.so.28, libgslcblas.so.0, libhdf5_serial.so.310 and
libhdf5_serial_hl.so.310. Binary SHA256
c15336505973a125318cd02e699656df09c8d01699476398cb60a2e04210e934.
Original MKS 288x128x128, t=4501.677840911209 M, a=.9375.

The exact independently pinned benchmark parameters are specified by
the M2 independent polarized reference workflow; 160x160 at 230 GHz,
160 microarcseconds, rcam=10000 M, theta=163°, phi=0°, mass 6.2e9 M_sun,
distance 16.9 Mpc, M_unit=1.672e26 g, Rlow=Rhigh=3, sigma_cut=1,
sigma_cut_high=-1, eps=.01, maxnstep=50000, xoff=.01, yoff=0,
counterjet=0, qu_conv=0, emission_type=4 (thermal Dexter).
Four OpenMP threads, 109.099 s wall. Raw HDF5 output 1463040 bytes,
SHA256 453daa73be42241dd2e26faa1a7e49e57b38dd0653c07386ca07f9957be2bcb9.
The exact output was independently read, checked finite/nonnegative I
and physical Stokes cone, and verified Ftot against summed Stokes I.

| Quantity | pinned SANE ipole (raw) |
|---|---:|
| I flux Jy | 0.47999831859282144 |
| Q flux Jy | -0.006548219260334896 |
| U flux Jy | -0.0028077181921335043 |
| V flux Jy | +0.0032066433466562934 |
| Net LP % | 1.4843338819532832 |
| Net CP % | +0.6680530373641709 |
| Mean LP % | 61.25621115316704 |
| EVPA deg (N=0) | -78.39575791638777 |

The independent scalar-only flux was 0.504826 Jy. An explicitly declared
zero-boundary Gaussian 20 microarcsecond calculation produces mean LP
31.229605676722525%, which need not match a published blur convention.
The separately reconstructed public-author historical beta2 diagnostic
uses unmodified [imtools](https://github.com/AFD-Illinois/imtools/tree/50f2629a4f5e8f62db2ec4813a3e18bf3cc27328)
and [eht-imaging](https://github.com/achael/eht-imaging/tree/94a78c717ed53ac04e458cf76531d2393fef1f62)
near the paper's publication, REx 160x160/160 microarcsecond profile,
20 microarcsecond blur, width_coeff=2. Center (82.38765063361893,
77.62437014463652) microarcseconds from the image edge, diameter
16.334747700651388 microarcseconds, radial width 22.176026535174525,
rmin=-14.008652684848832 (mask naturally starts at 0), rmax
30.343400385500217 microarcseconds; 2885 pixels, I_ann .41484831979530323
in the REx normalized image. No orientation or radius tuning.

The actual historical public-author default result is
beta2=0.2638623017870253-0.09755087585884163i,
magnitude .2813174144719348 and phase -20.289541047988735 degrees.
Published ipole-IL Table 3 .28165 and -20.307 degrees differ by .000332586
(0.118%) in magnitude and .017459 degrees. The actual private comparison
caller options/dependency versions are unavailable, so this near agreement
is not a claim of exact replication. NumPy1.26.4, SciPy1.13.1 and Astropy6.1.7
were used. The wrapper reinstates only missing deprecated NumPy dtype
aliases and skips unrelated imtools package-root plotting exports; both
pinned physics/source checkouts were unmodified. Source script
`validation/polarized_benchmark/historical_beta2.py` and raw result
`sane-ipole-historical-beta2.json` preserve this independent diagnostic.
The frozen executed original script hash was
bd6e7f6031d7be2eea47776d483d8a21bf7b8b451397159adde6f9cf279c081e;
the repository wrapper only parameterizes paths, verifies source and raw
HDF5 identity, and preserves the same REx/pmodes calls.
The published ipole-IL Table 3 metrics were 0.47976 Jy, net LP 1.5232%,
CP +0.64637%, blurred mean LP 31.264%, and EVPA -78.241 degrees
(https://arxiv.org/html/2303.12004, Table 3). The newly computed exact
reference's respective differences are about +0.0497% relative flux,
-0.0389 percentage points LP, +0.0217 pp CP, -0.0344 pp blurred mean LP,
and -0.1548 degrees EVPA. These reference-vs-publication differences are
not measurements of GRITE. Raw result and exact hash recorded
in `validation/polarized_benchmark/sane-ipole-reference-160.json`.

GRITE's currently admitted polarized coefficient domain still rejects
the exact snapshot, including theta_e=1.7278750522345632 and harmonic
1.1857810421850784e9 in the 2x2 native smoke attempt, before a complete
image could be emitted. This is not a matched native SANE image, no
zeroing or clipping unsupported states was used, and #28/#29/#30 stay
open. The independent reference serves future cold/high-harmonic
coefficient and image verification.
