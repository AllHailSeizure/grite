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
(a869c6bc2ee31ce5e211f8d201523c6c8f0c87c9,
https://github.com/AFD-Illinois/symphony/tree/a869c6bc2ee31ce5e211f8d201523c6c8f0c87c9)
agreed for four conversion probes to <4.4e-4 relative and one signed
rotation probe to 7.12e-4 relative; three slower rotation integrations
timed out. No results are invented for them.

Direct integration used unmodified Symphony susceptibility source, GCC
-std=gnu99 -O3 -fPIC -shared -fcommon, all C files excluding demo.c,
GSL development headers and libgsl.so.28/libgslcblas.so.0. Shared library
SHA256 a31c7b71b68591f630cfce3838070fb0b122453ee77bff5d0582eaf5421c2aa7.
The call was rho_nu(nu,30.,1.,acos(c),0,pol,10.,2.5,1.,1000.,1e10,3.5,10.,&error)
with pol=16 (Q), 18 (V), upstream nu_c=83977516.26735479 Hz. One thread
each, a 100-second subprocess timeout, the tested susceptibility source
itself documents harmonic limits 1–1000.

| nu/nu_c | cos pitch | term | Direct Symphony cm^-1 | wall s |
|---:|---:|---|---:|---:|
| 100 | +0.5 | Q | 2.4104999216743855e-17 | 18.666 |
| 100 | -0.5 | Q | 2.4104999216706397e-17 | 19.638 |
| 200 | +0.5 | Q | 2.2569904460759554e-19 | 25.426 |
| 500 | +0.8 | Q | -1.4928903091958318e-18 | 42.096 |
| 100 | -0.5 | V | -1.0429785367160287e-16 | 91.368 |

All five returned error=null; remaining V probes r=100,200 with c=+0.5,
and r=500 with c=+0.8 exited 124 after 100 seconds. The direct function
uses rho_nu_suscept, not rho_nu_fit.

Actual installed GRITE Windows native CI artifact for 2785857 (source
merge-test revision 0bbdbe625162ec6127c2c7f6e78398740400eb92, archive
SHA256 36b68e57e99ae0ae1a6d457adfb18c6ce1da4945068f3da37059dba71bf77f4a)
was tested at all 17 independent states through polarized-coefficients:
9 returned results with maximum measured direct Q/V errors 4.524221% /
2.166283%, and 8 rejected as intended. The known sign-error state returned
exit 2 and no image. The previous 4x4 RIAF analytic image maintained
bit-identical Stokes with the stricter guard; that particular image does
not encounter the excluded low-X region.

Issue #28 remains open for a validated error budget/full domain and
replacement of the problematic fit. Cold/high-harmonic material is not
accepted by relaxing the existing strict scalar or new polarized guards.
