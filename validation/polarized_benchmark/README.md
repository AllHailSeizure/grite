# M2 independent polarized reference controls

This path is development-only. It runs pinned upstream ipole
(7f7a482cf91125aeeeb9c431485bba680e8941d7) to obtain reference images for the
published [Prather et al. 2023](https://arxiv.org/abs/2303.12004) benchmark.
No third-party code is vendored. HDF5 outputs stay in CI artifacts.
Pull-request CI runs the small reproducible thin-disk reference. The
separately invoked workflow with include_sane=true also runs the exact
302 MB SANE source recovery and polarized calculation; it fails rather
than substituting data or marking failed recovery successful. Dataverse
returned HTTP 403 to two Actions runs (52679315001 and 52679608944);
this is an external-data research blocker, not a successful SANE check.
A green pull-request check is not a SANE pass and does not establish
agreement between GRITE and ipole, or close #30.

- Thin disk: 80 squared, a*=0.99, 10 solar masses, 0.05 pc, 1 keV,
  0.1 L_Edd/c^2, observer inclination 75 degrees, 40 M FOV and camera
  radius 10^4 M. Pinned ipole example.par uses Mdot=.01 and the source
  code's 10% efficiency definition, equivalent to the paper's convention. The pinned source has duplicate tentative global rmax_geo definitions; modern GCC requires its supported CFLAGS_CUSTOM=-fcommon option for the thin-disk model (no physics source patch). The build log records the complete flags.
- SANE: original Harvard Dataverse DOI 10.7910/DVN/XZECPF file 12137142,
  302010648 bytes, SHA256 c2d1dfdc8c92320ec77d22953f55c2b5d71b685496f5199c73a1280f20a0d537.
  Actual MKS 288x128x128, spin .9375, timestamp 4501.677840911209 M.
  160 squared at 230 GHz, 160 microarcsecond FOV, observer 163 degrees
  at azimuth 0, camera radius 10^4 M, 6.2e9 solar masses, distance
  16.9 Mpc, M_unit 1.672e26g, Rlow=Rhigh=3, sigma cut 1. Use explicit
  ipole thermal Dexter mode, no unpolarized-only flag.
- Neither benchmark is a fit to measured data. All output units, camera
  basis and orientation must be matched before claiming cross-code agreement.
  The reference script reports raw integrated Stokes quantities and an
  explicitly zero-boundary Gaussian 20 microarcsecond calculation. No
  beta2 or apparent image match is claimed without matched centering.
- The Table 1 analytic slab cases are tested in the native slab PR.
- GRITE's provisional thermal fit cannot be applied to the known cold
  cells of this benchmark; #28/#29/#30 stay open pending validation.
