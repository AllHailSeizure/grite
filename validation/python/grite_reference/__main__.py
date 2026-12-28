"""Run the independent high-precision verification suite (development only)."""
from __future__ import annotations

from grite_reference.validation import run_reference


def main() -> int:
    rows = run_reference()
    failures = 0
    for row in rows:
        result = "PASS" if row["passed"] else "FAIL"
        failures += not row["passed"]
        print(f"{result} {row['check']} {row['config']}: {row['detail']}", flush=True)
    print(f"{len(rows) - failures}/{len(rows)} reference checks passed.", flush=True)
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
