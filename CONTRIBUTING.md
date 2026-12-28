# Contributing to GRITE

Every PR targets `master`, links the issue it addresses, and documents the numerical/functional validation actually performed.

1. Run the relevant C++ CTest checks, installed-consumer and CLI tests, and optional independent reference validation for physics changes.
2. Open the PR and comment `@codex review`. Wait for the review.
3. Address findings, rerun affected tests, push the fix, and comment `@codex review` again. Repeat for each changed commit until the review is clean on the exact current head.
4. Merge only after the authenticated current-head Codex review is complete with no findings and no unresolved findings, and all required CI checks pass. A previous review or green CI alone is insufficient.

Do not weaken numerical gates, suppress invalid results, or propose a public package release as part of routine development.
