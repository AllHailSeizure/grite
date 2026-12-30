# Provisional polarized thermal coefficient validation (M2)

The production model combines the existing strict scalar coefficient evaluator
with the published Marszewski et al. (2021) polarized fractions and rotativities.
It is provisional, not a verified continuous coefficient table. Electron
temperature 3–100, harmonics 100–10^6, sin(pitch)>=0.3 and nu/nu_p>=100 are
initial guards; additionally X=4.5*(nu/nu_c)/(sin(pitch)*theta_e^2)>=20.
None of these guards is an assertion of fit accuracy everywhere inside.

Independent susceptibility integration of Shcherbakov (2008),
https://arxiv.org/abs/0809.0012, equations 5–10 and 11, uses complex-contour
quadrature of the difference alpha11-alpha22 and off-diagonal alpha12.
Electron eta=-1, projected magnetic field e1 (positive Q parallel to B),
rho_Q=-Re(alpha11-alpha22)/nu, rho_V=2 Im(alpha12)/nu. The script
`validation/tools/faraday_contour.py` and raw fixture
`validation/python/fixtures/faraday_contour.jsonl` are development-only and
independent of native GRITE. The script retains historic CGS constants
(printed in source), B=30 G, n_e=1 cm^-3. It samples 17 cases and varies
contour angles 0.05, 0.1, 0.2 rad and cutoff by factors 1/2 and 2.
The worst sampled numerical variation is 7.95e-12; the high-frequency
analytic Bessel limit (equations 34–35) at theta=10, nu/nu_c=1e8 matches
conversion to 1.01e-8 and rotation to 3.70e-11. These are numerical
convergence and normalization controls, not a rigorous quadrature bound.

## Known discrepancy (not a passing benchmark)

At theta=10, harmonic 210, signed cos(pitch)=+0.5, the independent result
is rho_Q=-2.354037428622457e-19 cm^-1, whereas the published fit gives
+7.197023717733333e-20 cm^-1, i.e. the wrong conversion sign. At harmonic
200 the Q fit is 2.37 times the independent result. The conversion zero
is bracketed around harmonic 205 in the direct integral versus around 212
in the fit. An explicitly conservative low-X exclusion prevents that
known bad region from being accepted as a full-Stokes plasma state.
The independent emissivity probes for excluded points remain in their
historical fixture; they do not establish full transfer correctness.

At sampled admitted temperatures/harmonics and signed pitches the
rotativity signs agree; full fit errors are recorded per probe in the
raw fixture. Among the sampled admitted states the measured maximum published-fit fractional errors are 4.5243% in Q conversion and 2.1663% in V rotation. The physical fit is not certified by a post-hoc tolerance. Independent Windows and Linux replays of the numerical reference agree within 3.29e-14 relative across all 17 cases.
An additional pinned upstream Symphony direct susceptibility calculation
agreed for four conversion probes to <4.4e-4 relative and one signed
rotation probe to 7.12e-4 relative; three slower rotation integrations
timed out. No results are invented for them.

Issue #28 remains open for a validated error budget/full domain and
replacement of the problematic fit. Cold/high-harmonic material is not
accepted by relaxing the existing strict scalar or new polarized guards.
