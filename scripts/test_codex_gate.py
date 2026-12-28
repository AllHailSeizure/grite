import json
import unittest
from codex_gate import cleared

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

if __name__ == "__main__":
    unittest.main()
