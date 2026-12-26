"""Offline fixtures for Issues events and their exact allowed mutations."""
import json
from pathlib import Path
import unittest

import triage


def issue(title="", body=None, labels=()):
    return dict(number=7, title=title, body=body, labels=[{"name": name} for name in labels])


class TriageTests(unittest.TestCase):
    def route(self, data, action="opened", label=None):
        calls = []

        def api(method, path, payload=None):
            if method == "GET":
                return data
            calls.append((method, path, payload))

        triage.route(dict(action=action, issue=data, label={"name": label}), api)
        return calls

    def test_area_and_category_are_closed_sets(self):
        catalog = json.loads((Path(__file__).parents[1] / "labels.json").read_text())
        allowed = set(catalog) | {"documentation", "bug", "enhancement"}
        for prefix, (kind, required) in triage.FORMS.items():
            for area, name in triage.AREAS.items():
                body = "### Area\r\n\r\n"+area+"\r\n\r\n"
                body += "".join(f"### {k}\n\nEvidence\n\n" for k in required)
                labels, missing = triage.intake(issue(prefix+" Example", body))
                self.assertEqual(missing, [])
                self.assertEqual(labels, {"triage", kind} | ({name} if name else set()))
                self.assertLessEqual(labels, allowed)
                self.assertEqual(self.route(issue(prefix, body, labels)), [])

    def test_missing_fields_do_not_reflect_issue_content(self):
        text = "### Area\\n$(whoami)\n### Problem\n_No response_\n### @unsafe\n::error::abc"
        calls = self.route(issue("changed title", text, ["enhancement", "triage"]))
        self.assertEqual(calls[0], ("POST", "issues/7/labels", {"labels": ["needs info"]}))
        self.assertEqual(calls[1][1], "issues/7/comments")
        self.assertIn("- Problem", calls[1][2]["body"])
        for token in ("whoami", "@unsafe", "::error::"):
            self.assertNotIn(token, str(calls))
        self.assertEqual(self.route(issue("free text"))[0][2], {"labels": ["triage"]})

    def test_reopen_does_not_spam_or_demote(self):
        self.assertEqual(self.route(issue("[Bug] crash", labels=["ready", "bug"]), "reopened"), [])
        self.assertEqual(len(self.route(issue("[Bug] crash"), "reopened")), 1)

    def test_delayed_event_leaves_new_state_intact(self):
        event = dict(action="labeled", label={"name": "triage"}, issue=issue(labels=["triage"]))

        def read_only(method, path):
            self.assertEqual(method, "GET")
            return issue(labels=["triage", "ready"])

        triage.route(event, read_only)

    def test_promotion_keeps_other_labels_and_ignores_removed_state(self):
        data = issue(labels=["needs info", "triage", "ready", "production", "bug"])
        self.assertEqual(self.route(data, "labeled", "ready"), [
            ("DELETE", "issues/7/labels/needs%20info", None),
            ("DELETE", "issues/7/labels/triage", None)])
        self.assertEqual(self.route(data, "labeled", "in progress"), [])
        self.assertEqual(self.route(data, "labeled", "bug"), [])
        with self.assertRaises(ValueError):
            self.route(dict(data, pull_request={}))
