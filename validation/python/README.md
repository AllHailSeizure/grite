# Independent high-precision reference (optional development tooling)

This is the original high-precision reference derived independently from separated Hamilton–Jacobi quadrature and a separate Boyer–Lindquist ODE implementation in [Simularity master 728d5d4a6b8e74c5cedd5ad1472d185ae44f92b5](https://github.com/AllHailSeizure/simularity/tree/728d5d4a6b8e74c5cedd5ad1472d185ae44f92b5/src/simularity/reference). The seven original Python modules are transferred with only namespace changes. No integrator, fixtures, equations, cutoffs or acceptance thresholds have changed. The source remains MIT-licensed with the original attribution retained.

The package is not a runtime dependency or part of the native library. Its independent R1–R5 checks run without Simularity, a native build, or any network-provided data. To run them in a prepared Python environment:

    cd validation/python
    python -m pip install -r requirements.txt
    python -m grite_reference

This is the first reference migration step. The native C++ parity fixtures and applicable independent NumPy/SciPy solver/model reference tests migrate separately. Simularity keeps its existing reference callers temporarily until their documented migration is completed; do not remove a working caller in this PR.


## Optional NumPy/SciPy geometry and trajectory parity

The original BL and Kerr–Schild numerical/reference harnesses also reside in
this development-only directory. They are not shipped as a native GRITE
dependency. The transferred code and associated m3/m4, charged-hole and
frozen fixture tests originate in the same Simularity revision, as listed
in geometry-source-provenance.json. Only import namespace and reference
checkout provenance are adapted. Geometry and trace formulas, test data and
acceptance thresholds are unchanged. The high-precision oracle remains
independent of this layer.

The parity suite builds the optional native adapter, copies that specific
build's extension into the validation namespace, and compares both
implementations directly. The C++ default build never needs this adapter.
See the CI workflow for the reproducible build invocation. The legacy
renderer helpers here are test fixtures for the original physics
implementation, not Simularity's observatory instrument pipeline.
