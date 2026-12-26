# Contributing to Darcy

## Direct development

Work directly on a topic branch, add a small reproducer and run the relevant checks below. Push the branch to run CI. When ready for integration, open a PR against the default branch with the expected outcome, test results and outstanding risks. Resolve review conversations before merging. No issue or external agent is required. For sensitive reports use [SECURITY.md](SECURITY.md).

## Optional intake

[Issue forms](https://github.com/LukasMosser/darcy/issues/new/choose) are available for incoming reports. Automation only triages existing issues.

1. The [triage workflow](.github/workflows/triage.yml) reads the live issue, applies a recognized area from the form and places it in [needs triage](https://github.com/LukasMosser/darcy/issues?q=is%3Aopen+label%3A%22needs+triage%22). It preserves existing area labels. Issue text cannot select the agent or trigger paid compute.
2. A maintainer checks reproducibility and scope. Use `needs evidence` for gaps. Remove that label and add `ready for agent` once the issue has acceptance criteria, a bounded change and a test plan.
3. Assign a human, Copilot or the OpenAI coding agent from the issue's Assignees menu. Review the issue contents first. GitHub access and usage limits still apply. Assignment moves the item to `in progress`. Unassigning returns it to triage. Closing removes the queue label.

### Agent tools

[AGENTS.md](AGENTS.md) supplies the working agreement for coding agents. GitHub Copilot has a [read-only triage profile](.github/agents/triage.agent.md), a [solver profile](.github/agents/solver.agent.md), a [benchmark reviewer](.github/agents/benchmark.agent.md) and an [offline setup job](.github/workflows/copilot-setup-steps.yml). The review instructions cover CUDA and benchmark changes. A maintainer can request Copilot review in the PR's Reviewers menu.

For a [Copilot assignment](https://docs.github.com/en/copilot/how-tos/use-copilot-agents/cloud-agent/use-cloud-agent-via-the-api), run the helper from a trusted checkout with your own authenticated GitHub CLI session. It previews the target by default. Appending `--start` sends the assignment and can consume Copilot usage. No personal token belongs in repository secrets.

```sh
python3 .github/scripts/handoff.py 123 --profile solver
```

## Local checks

Use Rust 1.92.0 and Python 3.12. No GPU or network is needed for the basic checks after toolchain installation.

```sh
cargo fmt --all --check
cargo clippy --locked --all-targets --features amg-bench -- -D warnings
cargo test --locked --all-targets --features amg-bench
cargo test --locked --doc
for suite in tests bench/flow bench/blackoil bench/model1 bench/spe10 bench/norne; do
    python3 -m unittest discover -s "$suite" || exit 1
done
```

[CI](.github/workflows/ci.yml) tests Rust on Linux, macOS and Windows. Linux also verifies the benchmark archives and compiles and links CUDA 12.8.1 for SM90. The `CI gate` job checks every dependency. Use a real GPU for execution checks and record the hardware. Modal workers are separate, manually authorized jobs.

## Maintainer setup

The checked-in [labels](.github/labels.json) and [rulesets](.github/rulesets) are applied by a maintainer from a trusted checkout. Inspect the JSON first. Run the preview below, then add `--apply` to create missing labels and create or reconcile only the named repository rulesets. Configure the rules after a successful CI run. Leave the default workflow token read-only. Enable Dependabot alerts and security updates in repository settings.

```sh
python3 .github/scripts/configure.py --repo LukasMosser/darcy --rules
```

The default branch requires a PR, a current successful CI gate and resolved conversations. The policy permits the sole maintainer to merge without a second account. It blocks deletion and force pushes. Two tag rulesets limit creation of `v*` tags to administrators and block later updates and deletion. Do not tag until the release commit has passed the rehearsal.

## Release procedure

1. Update Cargo.toml and Cargo.lock together in a reviewed PR. Use a stable `X.Y.Z` version. Merge after CI.
2. On the default branch run `gh workflow run release.yml` with publishing off. Review the three native ZIPs, CycloneDX inventories and SHA256SUMS in the Actions artifact. PRs changing the package script or release workflow rehearse packaging automatically.
3. To publish, an administrator creates an annotated `vX.Y.Z` tag on the reviewed commit and pushes that tag. A protected matching tag triggers the [release workflow](.github/workflows/release.yml). It checks default-branch ancestry, reruns CI, builds each archive and executes its three CPU programs on synthetic decks. The final job checks the remote tag and file hashes before publishing. An unprotected tag only rehearses.
4. For manual publication of an existing matching tag on the default branch tip, use the Release dispatch form with `publish` checked and the exact tag entered. GitHub provenance is optional on private repositories with entitlement. Set the repository variable `DARCY_ATTESTATIONS=true` only when available.
5. Verify downloaded artifacts with `sha256sum --check SHA256SUMS` from a directory containing all assets. For a bad release, document the problem, revert or fix via PR and publish a new patch version. Do not move the previous tag.

Native packages target Linux x86-64, macOS arm64 and Windows x86-64. CUDA builds use the source instructions in [README.md](README.md).
