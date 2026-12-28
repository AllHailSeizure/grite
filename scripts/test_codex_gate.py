import json
import unittest
from unittest.mock import patch
from codex_gate import cleared, reconcile_real_job

HEAD = "a" * 40

def review(**overrides):
    state = {"commit_sha": HEAD, "status": "completed",
             "has_any_findings": False, "has_unresolved_findings": False}
    state.update(overrides)
    return {
        "id": 1, "updated_at": "2026-01-01T00:00:00Z",
        "user": {"login": "chatgpt-codex-connector[bot]", "type": "Bot"},
        "body": "<!-- codex-pull-request-review-summary -->\n"
                "<!-- codex-review-state:v1 "
                + json.dumps({"code_review": state}) + " -->",
    }

class GateTest(unittest.TestCase):
    def test_exact_clean_bot_status(self):
        self.assertTrue(cleared([review()], HEAD))

    def test_stale_running_findings_and_missing_status(self):
        for item in [
            review(commit_sha="b" * 40),
            review(status="running"),
            review(has_any_findings=True),
            review(has_unresolved_findings=True),
            review(has_any_findings=None),
            review(has_unresolved_findings=None),
        ]:
            self.assertFalse(cleared([item], HEAD))
        self.assertFalse(cleared([], HEAD))

    def test_user_impostor_is_not_trusted(self):
        item = review()
        item["user"]["type"] = "User"
        self.assertFalse(cleared([item], HEAD))

    def test_latest_summary_supersedes_previous(self):
        latest = review(status="running")
        latest["id"] = 2
        latest["updated_at"] = "2026-01-02T00:00:00Z"
        self.assertFalse(cleared([review(), latest], HEAD))

    def test_same_head_request_invalidates_old_clean_summary(self):
        request = {"body": "@codex review", "created_at": "2026-01-02T00:00:00Z"}
        self.assertFalse(cleared([review(), request], HEAD))
        fresh = review()
        fresh["updated_at"] = "2026-01-02T00:00:01Z"
        self.assertTrue(cleared([fresh, request], HEAD))

    @patch("codex_gate.subprocess.check_call")
    @patch("codex_gate.api")
    def test_reconciliation_reruns_green_if_review_dirty(self, api, rerun):
        api.side_effect = [
            {"state": "open", "base": {"ref": "master"}, "head": {"sha": HEAD}},
            {"workflow_runs": [{"head_sha": HEAD, "pull_requests": [{"number": 7}],
                                "id": 42, "status": "completed", "conclusion": "success"}]},
            [[review(status="running")]],
        ]
        reconcile_real_job("owner/repo", 7, HEAD)
        rerun.assert_called_once_with(["gh", "run", "rerun", "42", "--repo", "owner/repo"])

    @patch("codex_gate.subprocess.check_call")
    @patch("codex_gate.api")
    def test_reconciliation_reruns_failed_if_review_clears(self, api, rerun):
        api.side_effect = [
            {"state": "open", "base": {"ref": "master"}, "head": {"sha": HEAD}},
            {"workflow_runs": [{"head_sha": HEAD, "pull_requests": [{"number": 7}],
                                "id": 42, "status": "completed", "conclusion": "failure"}]},
            [[review()]],
        ]
        reconcile_real_job("owner/repo", 7, HEAD)
        rerun.assert_called_once()

    @patch("codex_gate.subprocess.check_call")
    @patch("codex_gate.api")
    def test_reconciliation_never_reruns_other_head(self, api, rerun):
        api.return_value = {"state": "open", "base": {"ref": "master"}, "head": {"sha": "b"*40}}
        reconcile_real_job("owner/repo", 7, HEAD)
        rerun.assert_not_called()

    @patch("codex_gate.subprocess.check_call")
    @patch("codex_gate.api")
    def test_fork_without_pr_association_reconciles_exact_source(self, api, rerun):
        api.side_effect = [
            {"state": "open", "base": {"ref": "master"},
             "head": {"sha": HEAD, "repo": {"id": 123}, "ref": "fork-branch"}},
            {"workflow_runs": [
                {"head_sha": HEAD, "pull_requests": [], "head_repository": {"id": 456},
                 "head_branch": "fork-branch", "id": 43, "status": "completed", "conclusion": "success"},
                {"head_sha": HEAD, "pull_requests": [], "head_repository": {"id": 123},
                 "head_branch": "fork-branch", "id": 42, "status": "completed", "conclusion": "success"},
            ]},
            [[review(status="running")]],
        ]
        reconcile_real_job("owner/repo", 7, HEAD)
        rerun.assert_called_once_with(["gh", "run", "rerun", "42", "--repo", "owner/repo"])

if __name__ == "__main__":
    unittest.main()
