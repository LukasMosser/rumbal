import unittest
from unittest.mock import patch

import assign_codex as codex


class CodexTests(unittest.TestCase):
    def setUp(self):
        self.issue = dict(state="OPEN", id="I", url="issue", labels={"nodes": [{"name": "ready"}]},
                          assignees={"nodes": []})
        self.repo = dict(isPrivate=True, viewerPermission="ADMIN", issue=self.issue,
                         suggestedActors={"nodes": [{}, {"login": "openai-code-agent", "id": "C"}]})

    def test_only_openai_for_reviewed_unassigned_work(self):
        self.assertEqual(codex.plan(self.repo), ("I", "C"))
        for change in (dict(isPrivate=False), dict(viewerPermission="WRITE"),
                       dict(suggestedActors={"nodes": [{"login": "other-bot", "id": "B"}]})):
            with self.assertRaises(ValueError):
                codex.plan(self.repo | change)
        for change in (dict(state="CLOSED"), dict(assignees={"nodes": [{}]}),
                       dict(labels={"nodes": []}), dict(labels={"nodes": [{"name": "ready"}, {"name": "needs info"}]})):
            with self.assertRaises(ValueError):
                codex.plan(self.repo | {"issue": self.issue | change})

    def test_check_by_default_never_assigns(self):
        with patch("sys.argv", ["assign_codex.py", "5"]), patch.object(codex, "graphql", return_value={"repository": self.repo}) as api:
            codex.main()
            api.assert_called_once_with(codex.QUERY, number=5)
