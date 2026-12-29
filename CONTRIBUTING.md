# Contributing to GRITE

Every PR targets `master`, links the issue it addresses, and documents the numerical/functional validation actually performed.

**Review scope.** The full current-head Codex review loop applies to all
substantive changes, including code, physics, numerical methods, data,
tests, CI, dependencies, security, governance, and releases. A narrow
documentation exception is available only for a complete same-repository
textual diff modifying existing regular non-executable README.md or
Markdown below docs/ (at most ten files and 200 changed lines, with no
additions/deletions/renames of files or mode changes). Governance, security,
license, release, benchmark, test, verification, research and report paths
are excluded. Explicit review requests and unresolved findings still require
review. If eligibility is unclear or the gate cannot verify the diff, use
full review. Wait for the required Codex check's explicit documentation
exemption, all required CI, and maintainer merge authorization before merging
an exempt PR. This is not a review approval or a bypass.


1. Run the relevant C++ CTest checks, installed-consumer and CLI tests, and optional independent reference validation for physics changes.
2. For a non-exempt PR, open it and comment `@codex review`. Wait for the review.
3. Address findings, rerun affected tests, push the fix, and comment `@codex review` again. Repeat for each changed commit until the review is clean on the exact current head.
4. For non-exempt PRs, merge only after the authenticated current-head Codex review is complete with no findings and no unresolved findings, and all required CI checks pass. A previous review or green CI alone is insufficient.

Do not weaken numerical gates, suppress invalid results, or propose a public package release as part of routine development.
