# AGENTS.md

GRITE is the independently usable native engine. The runtime is C++20 and must not depend on Python, pybind11, Simularity, or any data download. Keep optional Python reference and numerical verification tools separate from production builds and packaging.

- Preserve strict binary64 floating-point settings. No fast-math, no hidden tolerance/resolution changes, no suppressed errors, and no unvalidated physics substitutions.
- Preserve the physical domain and units, including G=c=1 geometry and explicit cgs conversion at transfer boundaries. Engine-level verification includes independent reference results and quantified numerical evidence, not merely native-to-native agreement.
- Native CMake, installed-consumer and CLI checks must pass on Linux, Windows and macOS where supported. Verification of full physics is optional development tooling, not a runtime dependency.
- Target pull requests to `master` and follow [CONTRIBUTING.md](CONTRIBUTING.md). New physics and changed validation gates require explicit issue scope. No public release or registry publication without maintainer approval.
- Simularity is the observatory application, not a runtime or test prerequisite for GRITE. Avoid application/instrument specificity inside the engine.
