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


## Extended predeclared sampled verification

The 159-state direct-integral design samples theta={3,5,10,20,50,100},
harmonics={100,300,1000,3000,10000,30000,100000,300000,1000000}, and
positive cos(pitch)={.1,.5,.8,.95}, retaining X>=20. Three independent
cutoff/contour variants: no warnings/failures, worst sampled numerical
variation 1.78425e-10, no Q or V sign disagreement.
Maximum published-fit relative errors: Q 6.02083%, V 2.98816%.

A separate 128-state signed-pitch held-out grid, NumPy RNG seed 20261230,
uses 64 random log temperatures/harmonics with allowed signed pitch and
64 independently randomized states concentrated at X=20–25. Initially
127/128 converged to the predeclared reference-variation control of 1e-6;
the one longer-tail state (theta6.559408, harmonic7634.234692,
cos.913292, X1960.322224) had 1.05924e-5 cutoff sensitivity. That original
result remains in the fixture; extended cutoffs 20000/40000 using
three contour angles reduced variation to 3.13150e-12. No sign errors
remain in 287 grid/held-out states. Held-out maximum fit errors Q 5.92292%,
V 3.06299%. This is sampled evidence, not a certified uniform bound.

Direct compiled Symphony j_nu and alpha_nu (chi_method=20) tests:
B30 G, ne1 cm^-3, Stokes I/Q/V identifiers 15/16/18, six predeclared states
spanning allowed temperatures, harmonics and signed pitches, all 36 direct
calculations successful, no timeouts. Independent j/alpha with Planck
Kirchhoff relation agrees to <=3.639e-9 relative. Source fit fractions
Q/I and V/I varied from the numeric results by up to 10.5601% and
1.16538%. Absolute native coefficients use the independent strict scalar
Stokes-I model times the published polarization fractions.

Actual installed Windows artifact from d644e35 source merge-test
eba7c078e63d4ea38333733873fedbd72ef1a50d, archive SHA256
872f492190dd4fb2474675e3c70d60ce2e92fa9c937f1b44318056af3ffc12b0,
ran all 287 extended Faraday states using actual native
polarized-coefficients command. No rejected states or sign discrepancies,
maximum errors Q 6.020774%, V 3.062934%. Six additional direct-emission
comparison states (theta, harmonic, signed cosine):
(3,100,.1), (5,100,-.5), (10,500,.8), (20,3000,-.5),
(50,30000,.5), (100,1000000,.95).
Actual maximum Stokes I/Q/V emissivity error 3.767285%, 12.185544%,
2.992009%; absorptivity 3.767407%, 12.185677%, 2.992130%.
The existing harmonic-probe 15% tolerance was established before these
additional six states; all six meet it. No Faraday accuracy threshold
selected after the numerical results.

Reproduction tools: `validation/tools/faraday_grid.py`,
`faraday_holdout.py`, `emissivity_grid.py`, `emissivity_probe.py`.
Set SYMPHONY_REFERENCE_LIB to the compiled library from the same pinned
unmodified public Symphony source described above. JSONL direct integrals
and native actual run report are under `validation/python/fixtures`,
including the original and refined held-out state. The native regression
checks the same previously established sampled 15% emission tolerance and
signed Faraday agreement, rather than claiming every point is accurate to
the observed maximum. Full-domain certified bounds, cold/high-harmonic
support required for SANE and other media, and nonthermal models remain open.
