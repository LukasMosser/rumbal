"""Route form submissions. Never evaluate issue text or echo it to Actions."""
import json
import os
from pathlib import Path
import re
import subprocess
from urllib.parse import quote

AREAS = {
    "Tanks and aquifers": "tanks",
    "Wells and networks": "production",
    "Darcy coupling": "darcy",
    "CLI and Python": "interface",
    "Benchmarks and verification": "verification",
    "Documentation": "documentation",
    "CI and releases": "ci",
    "Other": None,
}
FORMS = {
    "[Bug]": ("bug", ["What went wrong", "Steps to reproduce", "Expected behavior"]),
    "[Numerics]": ("numerical discrepancy", ["Case and command", "Solvers and versions",
                                          "Expected and observed values"]),
    "[Feature]": ("enhancement", ["Problem", "Proposed behavior", "Acceptance criteria"]),
    "[Task]": ("task", ["Objective", "Scope", "Acceptance criteria"]),
}
STATES = {"triage", "needs info", "ready", "in progress"}


def intake(issue):
    """Only fixed label names can reach the API. Incomplete forms stay reviewable."""
    body = (issue.get("body") or "").replace("\r\n", "\n")
    chunks = re.split(r"^### ([^\n]+)\n", body, flags=re.MULTILINE)
    fields = {name.strip(): text.strip() for name, text in zip(chunks[1::2], chunks[2::2])}
    labels = {label["name"] for label in issue["labels"]}
    area = fields.get("Area", "")
    add = {AREAS[area]} if AREAS.get(area) else set()
    missing = []
    kind = next((pair for pair in FORMS.values() if pair[0] in labels), None)
    if not kind:
        kind = FORMS.get(issue["title"].split(" ", 1)[0])
    if kind:
        name, required = kind
        add.add(name)
        if area not in AREAS:
            missing.append("Area")
        missing.extend(key for key in required if fields.get(key, "") in ("", "_No response_"))
    if not labels.intersection(STATES):
        add.add("triage")
    if missing and not labels.intersection({"ready", "in progress"}):
        add.add("needs info")
    return add - labels, missing


def route(event, api):
    issue = event["issue"]
    number = issue["number"]
    if type(number) is not int or number <= 0 or "pull_request" in issue:
        raise ValueError("expected a GitHub issue")
    path = f"issues/{number}"
    if event["action"] == "labeled":
        # Maintainers promote work by adding a state. A stale event must never
        # remove a more recent choice. 'needs info' is independent of triage.
        chosen = event["label"]["name"]
        if chosen not in STATES:
            return
        current = {v["name"] for v in api("GET", path)["labels"]}
        original = {v["name"] for v in issue["labels"]}
        if chosen not in current or (current - original).intersection(STATES):
            return
        for old in sorted(current.intersection(STATES) - {chosen}):
            if {old, chosen} != {"triage", "needs info"}:
                api("DELETE", path+"/labels/"+quote(old, safe=""))
        return

    if event["action"] not in ("opened", "reopened"):
        return
    add, missing = intake(api("GET", path))
    if add:
        api("POST", path+"/labels", {"labels": sorted(add)})
    if missing and event["action"] == "opened" and "needs info" in add:
        message = ("Please add the missing details so we can reproduce or scope this request."
                   "\n\n" + "\n".join("- "+name for name in missing) +
                   "\n\nUse a synthetic case and omit any confidential inputs or credentials.")
        api("POST", path+"/comments", {"body": message})


def request(method, path, payload=None):
    args = ["gh", "api", "--method", method, "repos/"+os.environ["GITHUB_REPOSITORY"]+"/"+path]
    if payload is not None:
        args.extend(["--input", "-"])
    result = subprocess.run(args, text=True, check=True, stdout=subprocess.PIPE,
                            input=json.dumps(payload) if payload is not None else None)
    if method == "GET":
        return json.loads(result.stdout)


if __name__ == "__main__":
    route(json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text(encoding="utf-8")), request)
