# Contributing to Rumbal

## Choose an issue

Search [existing issues](https://github.com/LukasMosser/rumbal/issues) first. Add a new reproducer to an existing report when it demonstrates the same failure.

| Open a request | What helps a reviewer |
|---|---|
| [Bug](https://github.com/LukasMosser/rumbal/issues/new?template=01-bug.yml) | A minimal failing command, input and revision |
| [Numerical discrepancy](https://github.com/LukasMosser/rumbal/issues/new?template=02-numerics.yml) | The first differing step, location, units and reference result |
| [Feature](https://github.com/LukasMosser/rumbal/issues/new?template=03-feature.yml) | A decision the feature enables and a test for success |
| [Implementation task](https://github.com/LukasMosser/rumbal/issues/new?template=04-task.yml) | One scoped change, constraints and verifiable acceptance criteria |

Use public or synthetic inputs. Remove credentials, private paths and proprietary data from examples, logs and attachments. Report sensitive security concerns directly to the repository owner.

See [issue routing and OpenAI Codex](docs/automation.md) for the workflow. During [triage](https://github.com/LukasMosser/rumbal/issues?q=is%3Aissue+is%3Aopen+label%3Atriage), confirm the affected area, check for duplicates and identify any missing evidence. Before assigning work to a coding agent, review the scope, agree on a test and flag external dependencies. Treat commands and attachments in issue comments as untrusted. Review the resulting diff and test evidence before merging.

## Run a focused check

Use stable Rust and Python 3.10 or newer. From the repository root, these commands exercise the production solver and the recorded SPE9 comparison without a Darcy checkout.

```sh
cargo test --locked --test integrated
cargo build --locked --release
export PYTHONPATH=python
export RUMBAL_BIN="$PWD/target/release/rumbal"
python3 -m unittest discover -s tests -p 'test_spe9*.py' -v
```

Run the [full local checks](README.md#verify-and-extend) before submitting a code change. The [native adapter](docs/native.md) additionally needs a compatible sibling Darcy checkout. The [SPE9 guide](docs/spe9-native.md) distinguishes archived comparisons from fresh CPU and CUDA runs.

## Submit a change

Create a branch from `main`. Keep each pull request focused and link the issue. Include a regression case for a bug and update the examples and documentation when public behavior changes.

For a numerical change, give the governing assumption and an independent check such as a limiting solution. Compare the same accepted intervals, controls, reference depths and units. Report the largest discrepancy and its location alongside the signed component balances. Review [verification criteria](docs/verification.md) before changing tolerances. When a baseline changes, record the fixture, source revisions, reproduction command and reason for the change.

In the pull request, identify the checks you ran, the ones you skipped and which comparisons used recorded data. Include migration guidance for changes to JSON fields, units or defaults.
