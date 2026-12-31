# Dense radial-event root isolation (research)

Related: #46 and #51. This is validation-only; no new production ray/event or
transfer routing is enabled. Root enclosures concern the *mathematical dense
interpolant*, not integration error or the rounded Kerr-radius evaluator.

For positive Kerr-Schild radius r, the real Cartesian coordinates satisfy

```
r^4 - r^2 (x^2 + y^2 + z^2 - a^2) - a^2 z^2 = 0.
```

A DOP853 dense state component in the normalized step variable u is a
polynomial of degree at most 7. Substitution produces a polynomial of degree
at most 14. Rational arithmetic on exact binary64 input values constructs
the oracle power polynomial and Bernstein coefficients. The sign variation
bound (including parity) is for the open normalized interval: zero means no
interior roots; one means exactly one simple interior root; known endpoint
zeros are counted separately. Higher variation requires subdivision. An
identically zero polynomial, budget exhaustion, or unresolved tangencies are
not certified empty.

The outward-rounded Python and native C++ prototypes instead enclose each
binary64 addition, product and reciprocal via nextafter; exact zero/one
identities are retained only where sound. They refuse nonfinite arithmetic
or ambiguous regions. Native code requires round-to-nearest IEEE binary64
with gradual underflow, no fast-math or contraction; checks are performed on
entry. A known unique crossing with strict opposite signs is narrowed using
dyadic midpoint/quarter evaluations of its Bernstein coefficients; uncertain
signs never justify discarding an interval. Each subdivision/evaluation
counts toward an explicit work budget. Exact endpoints and unresolved
intervals must be handled by a future caller, not silently skipped. Native
tests build only under GRITE_BUILD_TESTS and are not installed.

## Frozen controls and limitations

One independently integrated escaping ray (pixel 22,24, 64 squared grid,
24 M FOV, camera radius 1000 M, inclination 163 degrees, spin .9375) uses
the geometry/camera of training MAD frame 05500 (original HDF5 SHA256
970c20083689e64addda326d9c6c0c7f143852779a45c0fc471fb6ffaae2fd10).
No observations or plasma samples are needed. The DOP853 integration
uses rtol 1e-11, atol 1e-13, max step 2 M, with max normalized null
residual 2.324e-11. The two radial thresholds are **manufactured** to test
near-pericenter double crossing, not actual emitting-radius thresholds.
At 2.555823115322297 M a 12-subinterval sign scan misses both roots;
the interval method encloses them:

- [0.4684770107269287, 0.4684770703315735]
- [0.4779161810874939, 0.47791624069213867]

The broader 2.55595259721741 M control also encloses both exact roots.
The frozen dense input fixture (NumPy 2.3.5/SciPy 1.17.0) reproduces
both rational and interval results without external data. The native
fixture additionally has 64 deterministic synthetic high-degree cases
(66 total, 30 exact oracle roots); these all resolved and correctly
enclosed on strict Linux GCC. Tangency, exact dyadic crossing, overflow,
nonnearest rounding, and exhausted budget have separate tests.

Reproduce from the repository root:

```sh
PYTHONPATH=validation/python:validation/tools python validation/tools/replay_radial_dense.py /tmp/radial.json
python validation/tools/generate_radial_cases.py validation/python/fixtures/radial-dense-fixture.json /tmp/radial-cases.txt
python -m pytest validation/python/tests/test_radial_bernstein.py validation/python/tests/test_radial_interval.py
cmake -S . -B build -DGRITE_BUILD_TESTS=ON
cmake --build build --target grite_radial_interval_tests
ctest --test-dir build -R grite_radial_interval_tests --output-on-failure
```

The fixture represents selected diagnostic rays, not a population-level
error estimate, no native event wiring, and no independent certification of
the nonpolynomial sigma, polar/azimuthal cell, or radiative routing roots.
#46 and #51 remain open until production integration/convergence gates
actually pass.
