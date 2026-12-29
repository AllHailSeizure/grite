"""Fail-closed current-head gate for the authenticated Codex review summary."""
from __future__ import annotations

import json
import os
import re
import subprocess

try:
    from review_policy import documentation_waiver
except ModuleNotFoundError:
    from scripts.review_policy import documentation_waiver
import time

BOT = "chatgpt-codex-connector[bot]"
CHECK_NAME = "Codex review gate"
STATE = re.compile(r"<!-- codex-review-state:v1 (\{[^\n]*\}) -->")


def cleared(comments: list[dict], head: str) -> bool:
    candidates = [
        c for c in comments
        if c.get("user", {}).get("login") == BOT
        and c.get("user", {}).get("type") == "Bot"
        and "<!-- codex-pull-request-review-summary -->" in (c.get("body") or "")
    ]
    if not candidates:
        return False
    latest = max(candidates, key=lambda c: (c.get("updated_at", ""), c.get("id", 0)))
    requests = [c.get("created_at", "") for c in comments
                if (c.get("body") or "").strip() == "@codex review"]
    if requests and latest.get("updated_at", "") <= max(requests):
        return False
    match = STATE.search(latest["body"])
    if not match:
        return False
    try:
        state = json.loads(match.group(1))["code_review"]
        return (
            state["commit_sha"] == head
            and state["status"] == "completed"
            and state["has_any_findings"] is False
            and state["has_unresolved_findings"] is False
        )
    except (ValueError, TypeError, KeyError):
        return False


def api(path, *args):
    raw = subprocess.check_output(["gh", "api", path, *args], text=True, encoding="utf-8")
    return json.loads(raw)


def reconcile_real_job(repo, number, head):
    """Re-run the real PR workflow when its conclusion contradicts latest review.

    The issue_comment workflow runs trusted default-branch code. It never
    fabricates the required check; GitHub reruns the actual polling workflow.
    """
    workflow = f"repos/{repo}/actions/workflows/codex-required.yml/runs"
    path = f"repos/{repo}/pulls/{number}"
    # The polling job can complete just as an edited summary arrives. Wait for
    # its real conclusion, checking the head and latest authenticated state.
    deadline = time.monotonic() + 1020
    while time.monotonic() < deadline:
        pr = api(path)
        if pr["state"] != "open" or pr["base"]["ref"] != "master" or pr["head"]["sha"] != head:
            return
        runs = api(workflow + f"?event=pull_request&head_sha={head}&per_page=100")
        def matches(run):
            if run["head_sha"] != head:
                return False
            associated = run.get("pull_requests") or []
            if associated:
                return any(p["number"] == number for p in associated)
            # Fork runs may omit pull_requests. Workflow only targets master,
            # so exact source repository, branch and head identify this PR.
            source = pr["head"]
            return (source.get("repo") is not None
                    and run.get("head_repository", {}).get("id") == source["repo"]["id"]
                    and run.get("head_branch") == source["ref"])

        own = [r for r in runs["workflow_runs"] if matches(r)]
        if not own:
            return
        run = max(own, key=lambda r: r["id"])
        if run["status"] != "completed":
            time.sleep(10)
            continue
        pages = api(f"repos/{repo}/issues/{number}/comments?per_page=100", "--paginate", "--slurp")
        comments = [c for page in pages for c in page]
        ok = cleared(comments, head) or documentation_waiver(api, pr, comments, repo, number)
        if (run["conclusion"] == "success") != ok:
            # Rerunning the actual workflow resets the required check to pending.
            subprocess.check_call(["gh", "run", "rerun", str(run["id"]), "--repo", repo])
        return
    raise SystemExit("Timed out waiting to reconcile required review workflow")


def main():
    repo = os.environ["REPO"]
    number = int(os.environ["PR_NUMBER"])
    pr = api(f"repos/{repo}/pulls/{number}")
    if pr["state"] != "open" or pr["base"]["ref"] != "master":
        return
    head = pr["head"]["sha"]
    pages = api(f"repos/{repo}/issues/{number}/comments?per_page=100", "--paginate", "--slurp")
    comments = [c for page in pages for c in page]
    reviewed = cleared(comments, head)
    waived = not reviewed and documentation_waiver(api, pr, comments, repo, number)
    ok = reviewed or waived
    # Never give a green check to a different commit after a concurrent push.
    if api(f"repos/{repo}/pulls/{number}")["head"]["sha"] != head:
        return
    checks = api(f"repos/{repo}/commits/{head}/check-runs?check_name=Codex%20review%20gate&per_page=100")
    own = [c for c in checks["check_runs"] if c["name"] == CHECK_NAME and c.get("app", {}).get("slug") == "github-actions"]
    payload = [
        "-f", "name=" + CHECK_NAME,
        "-f", "status=completed",
        "-f", "conclusion=" + ("success" if ok else "action_required"),
        "-f", "output[title]=" + ("Documentation-only: review not required" if waived else
                                  "Codex cleared the current head" if reviewed else "Current head needs a completed Codex review"),
        "-f", "output[summary]=" + ("Small same-repository documentation diff; required CI and branch protection remain in force." if waived else
                                    "Authenticated current-head review meets the existing gate." if reviewed else
                                    "Comment @codex review and repeat after fixes; wait for the authenticated current-head summary."),
    ]
    if own:
        latest = max(own, key=lambda c: c["id"])
        api(f"repos/{repo}/check-runs/{latest['id']}", "--method", "PATCH", *payload)
    else:
        api(f"repos/{repo}/check-runs", "--method", "POST", "-f", "head_sha=" + head, *payload)
    print(f"{CHECK_NAME}: {'documentation exemption' if waived else 'clear' if reviewed else 'waiting for review'} ({head})")
    if os.environ.get("RECONCILE_REAL_JOB") == "true":
        reconcile_real_job(repo, number, head)


if __name__ == "__main__":
    main()
