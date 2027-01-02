# GRITE — General Relativistic Imaging and Transfer Engine

GRITE is the General Relativistic Imaging and Transfer Engine. This is an independently buildable C++20 engine extracted from Simularity. The native library, CLI and installed consumer need no Simularity or Python. The optional Python adapter and reference verification suite are development/integration tooling, not native dependencies. GRITE 0.1.0 is the initial standalone engine version. No Python interpreter, pybind11, NumPy, SciPy, HDF5 or network connection is required by the C++ library. It uses C++20 and the platform thread library. The compiled thermal coefficient table is part of the C++ translation units, not a runtime download. The five frozen integer chunks live alongside the C++ implementation; the optional Python reference reads the same canonical native files from the source checkout. Their numerical checksum is unchanged.

## Configure, test, install, consume

From the GRITE repository root (use a C++20 compiler and CMake 3.20 or newer):

```sh
cmake -S . -B build/grite -DCMAKE_BUILD_TYPE=Release
cmake --build build/grite --config Release --parallel
ctest --test-dir build/grite -C Release --output-on-failure
cmake --install build/grite --config Release --prefix /absolute/path/to/grite-install
cmake -S tests/installed_consumer -B build/grite-client -DCMAKE_PREFIX_PATH=/absolute/path/to/grite-install -DCMAKE_BUILD_TYPE=Release
cmake --build build/grite-client --config Release
ctest --test-dir build/grite-client -C Release --output-on-failure
```

For Windows replace the example install prefix with an absolute Windows path. A downstream project needs only:

```cmake
find_package(GRITE 0.1.0 EXACT CONFIG REQUIRED)
target_link_libraries(my_application PRIVATE GRITE::core)
```

Use the same compatible compiler, runtime, architecture and build configuration as the installed static archive. This is an initial pre-1.0 source/API boundary, not an ABI stability promise. The compiled implementation and its existing public headers retain the `simularity` C++ namespace and include paths for compatibility; `<grite/version.hpp>` provides `grite::version` and `grite::revision`. Supply `-DGRITE_SOURCE_REVISION=<full lowercase Git SHA>` for a known source snapshot; otherwise it reports `unknown` rather than guessing from a surrounding repository. CI sets this explicitly to the actual checked-out build commit. The optional bridge exposes these values as `grite_version` and `grite_revision`. The exported target carries C++20, thread linkage and strict floating-point options needed by inline templates. Do not override those with fast-math.

For embedding, a downstream can disable `GRITE_BUILD_TESTS`, `GRITE_BUILD_CLI` and `GRITE_INSTALL`. The optional Python bridge is built only with `-DGRITE_BUILD_PYTHON_BINDINGS=ON`, and links the same `GRITE::core` target. The caller decides where the extension is installed.

## Native command-line interface

Standalone builds additionally produce an installed `grite` executable (optional `GRITE_BUILD_CLI`; disabled by default when embedded in Simularity). No Python, configuration generator or external astrophysical dataset is needed for these examples:

```sh
grite --version
grite trace --r 10 --observer static --pointing outward
grite trace --r 10 --pointing inward
grite trace --mass 1 --a 0.9 --charge 0 --r 10 --theta-deg 90 --dx 0 --dy 0 --dz 1
grite slab --j-nu 1e-18 --alpha-nu 4e-14 --nu-hz 2.3e11 --path-cm 1e11 --steps 48
grite gold --test 1 --size 2 --workers 1
```

Use the executable in the CMake install prefix's `bin/` directory (on Windows append `.exe`). `--help` lists all options; trace accepts finite geometric parameters in G=c=1 units, theta/phi in degrees and either a cardinal local pointing or three finite nonzero direction components. The CLI is a subset of the native API, not a restriction on what downstream C++ clients can do (arbitrary tetrads, custom media, coefficient callbacks and raw native grid views remain library interfaces).

Each numerical invocation prints one JSON object, schema version 1, with engine version, explicitly supplied source revision (or unknown), inputs and output. Trace includes classification, shifted frequency ratio, optional sky angles in radians, invariants and diagnostics; inapplicable fields are JSON null. An unresolved/invalid result is marked `resolved: false` with exit 3 rather than an invented direction. A physically captured ray is distinct from an integration failure. The slab returns invariant intensity `I_nu / nu^3` and optical depth, with explicit optical-depth cutoff status.

Gold runs use the existing analytic benchmark medium, camera and scale constants; the requested grid size is mandatory and never silently reduced. Incident `I_nu` in cgs per Hz per sr, dimensionless optical depth, and the native termination status per pixel are returned as flattened row-major arrays with shape [height,width], alpha increasing and beta decreasing. Camera radius and field span are in M units (geometric mass 1). The raw data are not integrated fluxes, simulated detector outputs, or evidence of astrophysical accretion evolution. The example is a small engine-level verification run, not the published production-resolution benchmark. File decoding, WCS/instrument calibration and comparisons remain the consumer's responsibility.

Exit 0 means the requested operation completed, exit 2 means invalid input/unsupported CLI option, exit 4 means deliberately incomplete checkpoint, and exit 3 means numerical failure. An error is reported to stderr; no partial Gold image is emitted if a ray failed. The CLI test exercises the analytic Schwarzschild and slab cases, strict cutoff, a small Gold grid, thread consistency and malformed arguments. The release pipeline also exercises the installed executable after relocating its prefix.

### Durable long-running batches

Image commands and trace-batch support native resumable checkpoints
(--checkpoint-dir, --checkpoint-batch-rays, --checkpoint-mode resume).
Use persistent storage outside the working directory, and verify an
independent backup before relying on a long run. See [the checkpoint
and clean-environment recovery guide](docs/checkpoints.md).

### Portable experiment files

Run a versioned, portable experiment independently of any GUI using `grite run FILE`. The [v1 run-file contract](docs/run-file-v1.md) documents every supported native parameter, relative assets and verified SHA-256 provenance. Start with the [Gold example](examples/gold-run-v1.json).

### Geometry, observer and image commands

```sh
grite geometry --x 10 --y 0 --z 0 --mass 1 --a 0.5
grite observer --r 10 --theta-deg 70 --a 0.5
grite trace-history --r 10 --pointing outward
grite trace-batch --r 10 --directions directions.txt --workers 2
grite disc --r 10 --r-out 30 --pointing inward
grite riaf --size 2 --r-g-cm 1e14 --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 20
grite jet --size 4 --r-g-cm 1e14 --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 40 --r-max 50 --a 0.5 --theta-deg 70 --kappa 4
grite grmhd --snapshot snapshot.txt --size 2 --nu-hz 2.3e11 --camera-radius-m 100 --fov-m 20
```

Geometry returns covariant and inverse Cartesian Kerr-Schild metric matrices in (T,x,y,z) order. Observer returns the Cartesian KS event, contravariant four-velocity, and tetrad rows. History adds finite accepted states to the trace schema (affine parameter, T,x,y,z,p_T,p_x,p_y,p_z); the compactified asymptotic tail is explicitly unsampled. Batch reads a plain text file with exactly three finite local direction components per line (no headers/comments), normalizes each nonzero direction and preserves input order. It returns per-ray status, frequency ratio and optional sky angles; an unresolved ray makes the command exit 3, without misclassifying capture. Disc returns native thin-disc hit/miss and status, radius, azimuth, g, g_inf and emission cosine; numerical failures exit 3.

RIAF and jet use M=1 uncharged geometry, explicit physical gravitational radius in cm and frequency in Hz. The jet requires explicit finite kappa with 3 < kappa <= 7; RIAF uses the strict thermal path. The scalar [Pandya et al. (2016), Eq. 38](https://arxiv.org/abs/1602.08749) kappa fit does not extrapolate beyond that kappa interval. The scalar API separately accepts explicit positive infinity as the thermal evaluator, not as evidence of a finite-kappa thermal limit. This restriction does not independently validate other fit parameters. Both use existing native plasma model defaults except for explicitly supplied options, echoed in JSON. Camera radius, FOV, model lengths and horizon gap are in M. Explicit image affine limits must be at least four times the camera radius (the native minimum); smaller limits are rejected rather than silently changed. Density scales are cm^-3, magnetic scales gauss, theta_e dimensionless. Image commands are limited to 2048 square and 256 workers, require camera outside emitting region and reject unresolved pixels without a partial image. They do not predict a dynamical flow, calculate detector flux or normalize displayed brightness.

### GRITE-SNAPSHOT-1 portable snapshot contract

UTF-8/ASCII whitespace-delimited decimal numbers in the following exact order (line breaks illustrative; comments not allowed). No HDF5/NumPy dependency:

```text
GRITE-SNAPSHOT-1
mks 0.5 0.3 0 0.82 14 0.5
6200000000 1.672e26
2 2 2
0.4054651081081644 0 0
1.295133582722913 0.5 3.141592653589793
1.5 20 1.3333333333333333
<8 primitive values per cell, 8 cells in this example>
```

The coordinate row contains system (mks or fmks), dimensionless spin, hslope, r0, poly_xt, poly_alpha and mks_smooth. The scale row is black-hole mass in solar masses and density-unit mass in grams. Then n1,n2,n3, lower native grid coordinates, positive spacings, inner/outer radii in M and gas gamma. Radial endpoints must agree with the coordinate mapping; azimuth must cover 0 to 2pi. Eight finite native primitive values per cell, ordered rho, internal energy, U1,U2,U3,B1,B2,B3 (code units), with nonnegative density and energy. Flatten in i,j,k,primitive C order (primitive varies fastest); coordinates are cell-centered. Exactly 8*n1*n2*n3 values, maximum 50 million values, with no trailing fields. Truncation, malformed values, wrong shape or inconsistent grid bounds are errors. The sample above is a header illustration, not an executable dataset.

The command constructs the existing native owned grid and strict thermal GRMHD medium; supported heating controls are listed by --help. It derives physical r_g from the supplied mass. Sheath-specific and nonthermal snapshot model options remain library interfaces. Supply and archive the original snapshot checksum yourself; the output includes the source path and parsed metadata but not file bytes. An external HDF5 converter must preserve code units, coordinate metadata and primitive order, not invent or rescale data. Unsupported cold thermal regimes still fail. No claim of observational validation follows from a synthetic grid CLI check.

## Native API inventory and contracts

| Concern | Headers and entry points | Boundary and assumptions |
| --- | --- | --- |
| Spacetime and coordinate transforms | `geometry.hpp`, `charts.hpp`, `constants.hpp`, `linalg.hpp` | Ingoing Cartesian Kerr–Schild, Kerr–Newman family (including Schwarzschild and flat limits); metric, inverse, derivatives, BL coordinate transformations and invariants. Geometric units G=c=1. BL chart transforms are not a promise of an independently native BL ray integrator. |
| Observers and trajectories | `camera.hpp`: `CartesianObserver::from_bl/from_ks`, `launch`, `pointing`; `worldline.hpp` | Covariant/contravariant quantities, tetrads and model-specific observer constraints; angle inputs radians; user-supplied proper acceleration callback. |
| Null geodesics | `trace.hpp`, `batch.hpp`, `hamiltonian.hpp`, `dop853.hpp`, `classify.hpp`, `polar.hpp`, `tail.hpp` | `trace_observer`, `trace_launch`, batch functions and explicit tolerances; output classification, frequency ratio, optional sky and diagnostic fields. For infinity-to-observer frequency shift, escaped-ray `frequency=1/E` under the unit local launch convention. Preserve unresolved/failure diagnostics. |
| Thin disks | `disc.hpp`, `disc_trace.hpp` | `ThinDisc`, `trace_disc_observer`, `trace_disc_hit`, `trace_disc_batch`; hit coordinates in geometric units and angles in radians, frequency ratios and status/order; not a dynamical accretion solver. |
| Unpolarized radiative transfer | `transfer.hpp`, `transfer_units.hpp`, `fluid.hpp`, model headers `gold2020.hpp`, `riaf.hpp`, `jet.hpp`, `synchrotron.hpp`, `thermal_table.hpp` | Caller-provided `TransferMedium` supplies comoving fluid state, emissivity and absorption coefficients in cgs and frequency in Hz. `integrate_ray`/`integrate_camera_batch` return invariant/intensity values, optical depth and stop status. Supply physical gravitational-radius scale explicitly; native code applies existing domain guards and thermal coefficient routing. No full-Stokes or GRMHD-evolution claim. |
| Snapshot-plasma sampling | `grmhd.hpp` | `GrmhdCoordinateMap`, `GrmhdGrid`, `GrmhdPlasma`, `GrmhdMedium`; supported MKS/FMKS coordinate metadata, primitive grid and physical unit normalization. `bind_view` is nonowning; caller must keep memory valid for the grid lifetime, or use `bind_owned`. HDF5 file decoding is not implemented here. |
| Numerical sky helpers | `sky.hpp` | Existing C++ spectral/solid-angle and pixel projection functions are kept intact for compatibility now. Source catalogs, astronomical coordinate metadata and display/instrument workflows are application-owned. Evaluate which helpers remain in the engine at extraction rather than changing algorithms here. |

The standalone consumer in `tests/installed_consumer/` deliberately includes only installed headers and links only the exported target. It independently checks an outward/inward Schwarzschild ray and the exact constant-coefficient slab solution.

## Package boundary

The optional Python verification suite includes the original independent
high-precision oracle and NumPy/SciPy numerical reference implementations,
their engine-level audit and parity tests, and frozen fixtures. These
are development-only, not requirements for the native library or CLI.
The optional native Python adapter is likewise not needed by C++ users.

Simularity owns source ingestion, observation and instrument tooling,
visualization, and application archives. It can embed the pinned native
GRITE implementation without a separate user installation. Native
accepted-step histories (geodesic and disk-hit paths) are finite sampled
diagnostics; the compactified asymptotic tail is not a finite trajectory,
and artificial disk-crossing nudges are explicitly indicated.

## Native release artifacts

The GitHub release packages contain the native CLI, static archive, headers,
relocatable CMake package, MIT license and source/build provenance. They
are built and tested independently on Linux x86-64, Windows x64 and the
macOS runner architecture. Each zip has a SHA-256 sidecar. Use a compatible
compiler/runtime for the static library; build from the tagged source for
another architecture.

Maintainers release by dispatching `Publish GRITE native release` on the
default branch with the exact reviewed commit and CMake version. It requires
the successful native/reference CI run on that exact master commit,
verifies archive checksums and provenance, then stages and publishes the
three native artifacts. A PR, development build, or CI merge-test revision
is not a release artifact.

## Optional independent reference verification

See [validation/python/README.md](validation/python/README.md) for the high-precision reference, its development-only dependencies and standalone R1–R5 invocation. The optional parity suite also covers geometry, trajectories, sky, thin-disc and transfer models, and the migrated independent physics audit. There is no requirement to install Simularity to run GRITE.

## Polarized slab (M2)

See [the full-Stokes slab contract](docs/polarized-transfer.md) for constant-coefficient emission, absorption, Faraday rotation and conversion, including analytic benchmark conventions. The provisional native polarized ray imaging path supports `polarized-riaf` and `polarized-grmhd` for the current research domain, with explicit rejections outside it. A published thermal fit is not ground truth: the independently detected conversion-sign discrepancy excludes X<20; the remaining domain is not yet continuously validated. Real KHARMA snapshot and complete benchmark verification remain open.
