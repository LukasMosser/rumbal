import unittest
from unittest.mock import patch

import assign_codex as codex


class CodexTests(unittest.TestCase):
    def setUp(self):
        self.issue = dict(state="OPEN", id="I", url="issue", labels={"nodes": [{"name": "ready"}]},
                          assignedActors={"nodes": []})
        self.repo = dict(isPrivate=True, viewerPermission="ADMIN", issue=self.issue,
                         suggestedActors={"nodes": [{}, {"login": "openai-code-agent", "id": "C"}]})

    def test_only_openai_for_reviewed_unassigned_work(self):
        self.assertEqual(codex.plan(self.repo), ("I", "C"))
        for change in (dict(isPrivate=False), dict(viewerPermission="WRITE"),
                       dict(suggestedActors={"nodes": [{"login": "other-bot", "id": "B"}]})):
            with self.assertRaises(ValueError):
                codex.plan(self.repo | change)
        for change in (dict(state="CLOSED"), dict(assignedActors={"nodes": [{"__typename": "Bot"}]}),
                       dict(labels={"nodes": []}), dict(labels={"nodes": [{"name": "ready"}, {"name": "needs info"}]})):
            with self.assertRaises(ValueError):
                codex.plan(self.repo | {"issue": self.issue | change})

    def test_check_by_default_never_assigns(self):
        with patch("sys.argv", ["assign_codex.py", "5"]), patch.object(codex, "graphql", return_value={"repository": self.repo}) as api:
            codex.main()
            api.assert_called_once_with(codex.QUERY, number=5)

    def test_assignment_requires_the_returned_openai_bot_id(self):
        for result_id in ("C", "other"):
            result = {"assignedActors": {"nodes": [{}, {"id": result_id}]}}
            replies = [{"repository": self.repo}, {"addAssigneesToAssignable": {"assignable": result}}]
            with patch("sys.argv", ["assign_codex.py", "5", "--assign"]), patch.object(
                    codex, "graphql", side_effect=replies) as api:
                if result_id == "C":
                    codex.main()
                else:
                    with self.assertRaises(SystemExit):
                        codex.main()
                api.assert_called_with(codex.ADD, issue="I", agent="C")
