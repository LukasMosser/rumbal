# Operating the Rumbal repository

## From a request to a tested change

1. [Open an issue](https://github.com/LukasMosser/rumbal/issues/new/choose). Choose **Bug**, **Numerical discrepancy**, **Feature** or **Implementation task**. Scope one issue to one reviewable outcome. Use synthetic data.
2. Review the [triage queue](https://github.com/LukasMosser/rumbal/issues?q=is%3Aissue+is%3Aopen+label%3Atriage). Issue intake uses the selected area and form labels. Incomplete forms receive a single request for missing evidence on opening. Requests from the API or CLI with no recognizable form still enter triage. No issue text is executed or sent to a model by this workflow.
3. Check duplicates, expected behavior and the smallest independent test. Apply `needs info` for missing evidence. Once the acceptance criteria are clear, add `ready`. Intake clears stale state labels and leaves technical labels alone. Use `in progress` to mark active work and `triage` for reassessment. A reopened issue preserves its existing status if present.
4. Choose a human or [assign the issue to Codex](https://docs.github.com/en/copilot/concepts/agent-capabilities/about-agents/about-third-party-coding-agents). Select **Codex by OpenAI** in the issue's assignee picker. Review the proposed scope and any usage charges before starting. The agent receives the repository's [working instructions](../AGENTS.md). Assigning an issue is a separate decision from labeling it.
5. In a pull request, link the issue, describe the test evidence and use `Closes #N` only for finished work. The labeler uses changed file names without executing the PR. Review the resulting area and release-note labels. Add `bug`, `enhancement`, `numerical discrepancy` or `breaking change` as appropriate. The repository owner reviews the change and the checks before squash merge.

### Scripted Codex assignment

Run these commands from a trusted checkout of `main` authenticated with the GitHub CLI. Substitute the issue number. The first command makes only read requests. The second explicitly starts a GitHub-hosted OpenAI task and may use billable credits. Never put credentials in issue text.

```sh
python3 .github/scripts/assign_codex.py 123
python3 .github/scripts/assign_codex.py 123 --assign
```

The helper checks the fixed private Rumbal repository, administrator access, GitHub's eligible agent list, open status, an empty assignee list and `ready` status. It refuses to substitute another agent. The GitHub UI does not enforce the helper's extra checks. If GitHub reports an assignment error, inspect the issue before retrying.

### Optional Codex triage comments

[The agent workflow](../.github/workflows/agent-triage.md) is separate from GitHub's native assignee. This opt-in integration runs Codex in Actions and requires a dedicated OpenAI API credential. It defaults off. No key is required for rule-based routing or the GitHub assignee picker.

To enable it, the owner can add `CODEX_API_KEY` as a [repository Actions secret](https://github.com/LukasMosser/rumbal/settings/secrets/actions) and set the [Actions variable](https://github.com/LukasMosser/rumbal/settings/variables/actions) `ENABLE_AGENT_TRIAGE` to `true`. Limit the key to a project with monitored usage. Review which issue and repository data can be processed. A maintainer with write access can then post `/triage` as an issue comment. The Codex job has read permissions and restricted tools. The model step and the separate detection step each have a ten-minute limit. A separate safe output can post at most one recommendation on the triggering issue. It cannot assign agents, merge code or publish a release. Turn the variable off to disable future runs.

The source and generated lock workflow must change together. With GitHub Agentic Workflows CLI v1.2.2 and the corresponding pinned setup action, regenerate using

```sh
gh aw compile agent-triage --action-mode action --action-tag 53d0749e19424a918acd82b4d140264ce48f2f14 --no-check-update
```

Review updates to the [compiler and authentication settings](https://github.github.com/gh-aw/reference/auth/) and every newly requested permission. Do not put a local GitHub login token or a ChatGPT session credential into Actions.

## Verification and delivery

[Verify](https://github.com/LukasMosser/rumbal/actions/workflows/verify.yml) runs on pull requests and every push to `main`. Its `Required checks` job requires all quality and matrix jobs to succeed. Linux, Apple silicon macOS and Windows build the CLI, run the tests and smoke-test extracted packages. Linux publishes six offline comparison reports, including the recorded [Volve oil entry study](../bench/volve/oil-entry.md), as a seven-day artifact. The evidence distinguishes recorded data from live solver runs. The required Linux job checks the Darcy pin and runs live CPU tank, connected, production and native comparisons. OPM Flow and H100 results use recorded data.

The repository has a single owner. Pull requests, resolved conversations, the successful GitHub Actions check and a linear history protect `main`. Requiring a second review would block the sole maintainer. Revisit review counts when adding maintainers. Keep generated releases immutable and use a new version for corrections. Follow the [release runbook](releases.md) to rehearse a candidate or deliberately publish a private release.

Dependabot checks root Cargo and GitHub Actions weekly. The native lockfile needs manual review alongside Darcy. Review security update PRs before merge. For generated agent workflows, keep the Markdown and pinned lock file synchronized. See the [security policy](../SECURITY.md).
