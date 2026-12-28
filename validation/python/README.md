# Independent high-precision reference (optional development tooling)

This is the original high-precision reference derived independently from separated Hamilton–Jacobi quadrature and a separate Boyer–Lindquist ODE implementation in [Simularity master 728d5d4a6b8e74c5cedd5ad1472d185ae44f92b5](https://github.com/AllHailSeizure/simularity/tree/728d5d4a6b8e74c5cedd5ad1472d185ae44f92b5/src/simularity/reference). The seven original Python modules are transferred with only namespace changes. No integrator, fixtures, equations, cutoffs or acceptance thresholds have changed. The source remains MIT-licensed with the original attribution retained.

The package is not a runtime dependency or part of the native library. Its independent R1–R5 checks run without Simularity, a native build, or any network-provided data. To run them in a prepared Python environment:

    cd validation/python
    python -m pip install -r requirements.txt
    python -m grite_reference

This is the first reference migration step. The native C++ parity fixtures and applicable independent NumPy/SciPy solver/model reference tests migrate separately. Simularity keeps its existing reference callers temporarily until their documented migration is completed; do not remove a working caller in this PR.
