# Sampled pericenter eligibility-transition control

Research-only follow-up to [the nine-path diagnostic](sane-path-diagnostic-candidate.md) and [issue #28](https://github.com/AllHailSeizure/grite/issues/28#issuecomment-8216228200). It is neither a continuous-interval certificate nor a validated transfer solution. The target is **only** the candidate high-harmonic diagnostic contribution in the two bottom quadrant rays over affine [10000,10009] M, not the whole ray. Samples outside this candidate subset are excluded from this subtotal by construction, not presumed physically zero.

Run with optional h5py/NumPy/SciPy and PYTHONPATH=validation/python:

    python validation/tools/sane_transition_probe.py ORIGINAL.h5 report.json

The raw input is the exact original SANE 302010648-byte HDF5 defined in the nine-path diagnostic, never bundled. Source SHA is verified by the tool. Geometry uses DOP853 rtol 1e-12, atol 1e-14, max step 4M. The output fixture contains only compact geometry and quadrature diagnostics, not raw data: the original two byte-identical Windows raw reports used CRLF and had SHA256 e053fc044dcf5ddf002424c3d35710ca912e06c72019b838a52df51d42cc0264. The retained Git blob uses LF normalization (SHA256 cd26b0ea422657c52b635a721027d8d8775aaa358bed754d0e158ba627fccfcb); the script now explicitly writes UTF-8/LF on all platforms. The report data are unchanged.

Each mesh entry reports sampled totals in order [eligible affine length (M), absolute rho_Q depth, absolute rho_V depth, signed rho_V depth]. Candidate-only midpoint and Gauss-Legendre totals are not whole-ray optical depth or net rotation. A nested mesh of widths .01/.005/.0025/.00125 M detects changes of the binary candidate membership at its adjacent sampled nodes. The transition bracket is bisected to <1e-7 M. Composite Gauss-Legendre orders 4 and 8 integrate detected eligible pieces on panels no longer than .01 M; the report explicitly counts unexpected noneligible quadrature nodes separately.

Both rays give stable transition-detected quadrature across all four discovery meshes, with six transitions (left) and two (right), no unexpected noneligible nodes. Absolute V 8-node results 0.0024964702864 and 0.0025448030406, relative 4/8-node changes 2.36e-5 and 7.26e-6. The ordinary midpoint result continues to depend on mesh. The earlier whole-path instability thus includes a concrete sampled cause: discontinuous membership in the restricted coefficient domain and narrow candidate contributions near pericenter.

Even agreement between nested detection meshes cannot prove no missed even-numbered transitions within an interval. Rigorous interval-valid primitive interpolation, paths and classification, missing coefficient domains, and whole-ray transfer convergence/error budget remain required. Do not use this research output to weaken production or close issues #28-30.
