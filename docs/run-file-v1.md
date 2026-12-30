# Portable experiment input v1

A portable run file is a native GRITE experiment, not a shell script. No GUI, Python, networking, environment variables or execution orchestration is required. An independent program may construct the file.

```sh
grite run /some/portable/folder/gold-run-v1.json > result.json
```

See [gold-run-v1.json](../examples/gold-run-v1.json). Copy the JSON and any referenced assets preserving relative paths, then use a compatible standalone GRITE executable. Current working directory does not determine asset resolution. Only the underlying native CLI runs the experiment. Standard output is the existing one-object CLI JSON result, enriched with a top-level `run_file` object, not a file written by the solver. Existing CLI commands are unchanged.

## File schema

A strict JSON object (maximum 65,536 bytes, ASCII strings) containing **exactly** these fields:

- `schema_version`: integer 1.
- `engine`: string "GRITE".
- `engine_version`: exact native engine version string (currently "0.1.0").
- `engine_revision`: either `null` (any revision at that exact engine version supporting v1) or the exact lowercase 40-hex source revision. A revision of "unknown" cannot satisfy a requested exact revision.
- `command`: one of "gold", "riaf", "grmhd", "trace-batch".
- `parameters`: object of all effective command options listed below. Names are direct CLI option names without the leading `--`; values are JSON numbers, except explicit text enums. Integral values must be written as decimal integers, not floating tokens or strings. No omissions, defaults, unknown parameters, duplicates, nonfinite values or arbitrary commands.
- `assets`: object with exactly the listed asset keys for the selected command. Analytic commands use `{}`. Each asset entry has `path` (portable forward-slash relative path) and `sha256` (64 lowercase hex digits). No absolute paths, path traversal, symlinks, missing files, or arbitrary downloads. Components use ASCII letters/digits, underscores, hyphens, dots and internal spaces; leading/trailing spaces, trailing dots and Windows reserved device names are rejected. Maximum path length is 1024 characters, maximum bytes per asset 2 GiB. Data readers retain their native dimension/row limits. Assets are hashed on the same stream the native parser consumes; mismatches fail before the solver.

## Parameters and units (all listed keys required)

| Command | Parameter keys | Units/semantics |
|---|---|---|
| gold | test, size, camera-radius-m, fov-m, workers, tau-cut, rtol, atol, n-sub | Published test 1..5, explicit square size (1..2048), camera radius ≥100 M, FOV >0 M, workers 1..256, optical depth cutoff, tolerances and subdivisions. Remaining model constants, frequency and physical radius are part of the versioned Gold model; result reports these and derived settings. |
| riaf | a, r-g-cm, size, workers, camera-radius-m, fov-m, theta-deg, phi-deg, nu-hz, lam-max, rtol, atol, tau-cut, n-sub, r-max, r-ref, n-e0, n-index, theta-e0, theta-index, scale-height, kappa-k, kappa-ff, b-geometry, b-norm, b0, b-index, plasma-beta, ion-temperature-ratio, helical-pitch, horizon-gap | Same scalar uncharged Kerr model as direct CLI. M=1, lengths in M unless r-g-cm (cm), angles deg, frequency Hz, density cm^-3, magnetic magnitude G, dimensionless spin/temperature and remaining ratios/indices. b-geometry = toroidal/helical/vertical, b-norm = direct/beta. Explicit lam-max ≥4 camera-radius-m. |
| grmhd | size, workers, camera-radius-m, fov-m, theta-deg, phi-deg, nu-hz, lam-max, rtol, atol, tau-cut, n-sub, r-high, r-low, sigma-cut, gamma-electron, gamma-proton, horizon-gap | Same native snapshot model and camera/transfer conventions as direct CLI; mass, physical scales and spin from the `snapshot` asset in GRITE-SNAPSHOT-1 text format. Heating ratios, magnetization cutoff and species gammas dimensionless. |
| trace-batch | mass, a, charge, r, theta-deg, phi-deg, observer, workers, rtol, atol, lam-max, nfev-max | Same geometric G=c=1 conventions as direct CLI, angles deg, observer = static/zamo/infall/prograde/retrograde; local direction asset `directions` contains three finite components per row. |

All selected numerical arguments are passed to the existing CLI validators, model domain checks and solver. In particular native strict thermal limits and unresolved output handling are unchanged; valid file syntax alone does not imply a physically valid or successful run. Direct CLI parameters outside this explicit subset are not silently accepted. No polarization, time-series orchestration, arbitrary command injection or automatic execution of additional files.

## Output and reproducibility

The command and all existing output fields retain their native semantics. For example, image fields retain row-major beta-decreasing/alpha-increasing pixel order, `intensity_unit` erg s^-1 cm^-2 Hz^-1 sr^-1, and explicit observing frequency, geometric camera settings, physical length scale and per-pixel status. These are not observed fluxes. Source distance, detector response and physical observation metadata belong to the downstream observer.

The additional field has form `"run_file":{"schema_version":1,"sha256":"<SHA-256 of exact JSON file bytes>","assets":{"snapshot":{"path":"assets/snapshot.txt","sha256":"<verified asset hash>"}}}`. The original `engine_version` and `engine_revision` record the executing binary, and `input` (or legacy command-specific fields) records effective native settings. Raw digest deliberately changes when file whitespace changes. The snapshot path in existing output is the relative asset path from the request, not a machine-specific absolute path.

Exit codes match native CLI: 0 success, 2 invalid input/domain, 3 numerical/solver failure (including the existing diagnostic unresolved batch result if applicable). Unsupported or malformed data does not produce a successful partial image. Do not interpret a partially unresolved diagnostic as an observation. Installed native tests check relocated input bundles from another working directory, actual direct-vs-file command output, asset hashes, strict failed cases and prior native verification.

