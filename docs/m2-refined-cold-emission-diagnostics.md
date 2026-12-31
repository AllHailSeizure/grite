# Refined cold thermal harmonic bounds (research only)

Part of #28, M87 reproduction. This diagnostic narrows an upper envelope for
classical thermal synchrotron Stokes I emissivity/absorption using the same
harmonic formulas as the original high-harmonic diagnostic. It does not
calculate a coefficient, a signed Faraday term, or a certified ray integral.
No native routing, domain, physics, or acceptance threshold changes.

The derivation and rejection rules are in
`validation/tools/high_harmonic_bounds_refined.py`. Independent controls:
direct high-precision Bessel kernels at 108 resonant states; lower normalized
Bessel K2 integral at 301 temperatures and four independent mpmath evaluations;
27 already frozen direct-emission cases and five direct polarized harmonic
controls; two independently converged near-equator thermal sums; 27 frozen
cold RIAF probes; invalid-domain rejection. The additional near-equator grid
is research work: a coarse 64→128-node direct sum failed its convergence
criterion at a higher-ratio state, so the grid is not declared certified.
Rectangle count overestimates each bin by at most the +1 term; independent
refinement need not monotonically tighten numerical envelopes.

The two independently traced lower-corner rays through the earlier frozen
analytic M87 training candidate (parameters and state provenance in the
fixture) were split exactly at the cold boundary theta_e=3. Four-node
quadrature, interval cap 0.5 M, 520 sampled nodes per ray, 512 gamma bins and
128 y bins per side. No sampled point was excluded. The refined diagnostic
reproduced the earlier exploratory path-summed point envelopes:

| Ray | log sampled j integral upper | log sampled alpha integral upper | old log sampled j upper | old log sampled alpha upper |
|---|---:|---:|---:|---:|
| SW | -19.6718581058 | -11.2764890720 | 10.2546194039 | 18.6485159363 |
| SE | -20.2980406202 | -11.8616584618 | 10.0718172944 | 18.5067428314 |

These sampled values correspond to ~2.86e-9 and ~1.53e-9 in the observer
emissivity integral and optical depth ~1.27e-5 and ~7.06e-6. The whole
scalar traced intensity was 5.939e-6 and 2.350e-6, respectively. However the
same cold ray segments' independent susceptibility quadratures yielded
absolute integrated Faraday-rotation coefficients ~0.219 and ~0.436 radians.
They must not be treated as vacuum. A sampled envelope is not a continuous
interval proof, and an integrated absolute rho_V is not a net EVPA.

A broader high-harmonic/near-equator reference audit is still required,
including unsupported states, rigorous interval control and full transfer
matrix errors, before changing production admission. This is not a
claim of reproducibility of the EHT images or an excuse to omit cold cells.

Research replay identifiers: independently traced point-sum report SHA256
`69eac885f25a3e0f53b708722be554bd6dc3c839c7f2a6c9668f9b9853fed117`;
frozen point fixture SHA256
`21d97a2ae228df1e1cf5b5fec64fe4dadbec8419add82464bf050bfbb65934fc`.
