"""Check or assign one reviewed Rumbal issue to GitHub's OpenAI coding agent."""
import argparse
import json
import subprocess

BOT = "openai-code-agent"
QUERY = """
query($number: Int!) {
  repository(owner:"LukasMosser", name:"rumbal") {
    isPrivate
    viewerPermission
    issue(number:$number) {
      id url state
      labels(first:100) { nodes {name} }
      assignedActors(first:10) { nodes { __typename } }
    }
    suggestedActors(first:100, capabilities:[CAN_BE_ASSIGNED]) {
      nodes { ... on Bot { id login } }
    }
  }
}
"""
ADD = """
mutation($issue:ID!, $agent:ID!) {
  addAssigneesToAssignable(input: {assignableId:$issue, assigneeIds:[$agent]}) {
    assignable { ... on Issue { assignedActors(first:10) { nodes { ... on Bot { id } } } } }
  }
}
"""


def graphql(query, **variables):
    result = subprocess.check_output(
        ["gh", "api", "--hostname", "github.com", "graphql", "--input", "-",
         "-H", "GraphQL-Features: coding_agent_model_selection"],
        text=True, input=json.dumps(dict(query=query, variables=variables)))
    return json.loads(result)["data"]


def plan(repo):
    if not repo["isPrivate"] or repo["viewerPermission"] != "ADMIN":
        raise ValueError("expected a private Rumbal repository and an administrator")
    issue = repo["issue"]
    if not issue or issue["state"] != "OPEN":
        raise ValueError("expected an open issue")
    labels = {node["name"] for node in issue["labels"]["nodes"]}
    if "ready" not in labels or labels.intersection({"needs info", "triage", "in progress"}):
        raise ValueError("review scope and acceptance criteria, then apply only the ready state")
    # The older assignees connection is user-only. Include existing agent tasks.
    if issue["assignedActors"]["nodes"]:
        raise ValueError("already assigned, check for overlapping work")
    agents = [b["id"] for b in repo["suggestedActors"]["nodes"]
              if b.get("login", "").removesuffix("[bot]") == BOT]
    if len(agents) != 1:
        raise ValueError("GitHub does not offer the OpenAI coding agent here")
    return issue["id"], agents[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("number", type=int)
    parser.add_argument("--assign", action="store_true", help="start one GitHub-hosted Codex task, which may incur charges")
    args = parser.parse_args()
    repo = graphql(QUERY, number=args.number)["repository"]
    issue, agent = plan(repo)
    print(repo["issue"]["url"], "eligible for", BOT)
    if args.assign:
        result = graphql(ADD, issue=issue, agent=agent)
        nodes = result["addAssigneesToAssignable"]["assignable"]["assignedActors"]["nodes"]
        if not any(a.get("id") == agent for a in nodes):
            raise SystemExit("GitHub did not confirm assignment. Check the issue before retrying.")
        print("GitHub confirmed assignment to", BOT)


if __name__ == "__main__":
    main()
