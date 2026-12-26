"""Preview or start one Copilot assignment with the maintainer's local gh identity."""

import argparse
import json
import subprocess


def assignment(repo, branch, issue, profile):
    labels = {item["name"] for item in issue["labels"]}
    if (
        "pull_request" in issue
        or issue["state"] != "open"
        or issue["assignees"]
        or "ready for agent" not in labels
        or labels & {"needs evidence", "needs triage", "in progress"}
    ):
        raise ValueError("Expected an open, unassigned issue marked ready for agent")
    return {
        "assignees": ["copilot-swe-agent[bot]"],
        "agent_assignment": {
            "target_repo": repo,
            "base_branch": branch,
            "custom_agent": profile,
            "custom_instructions": "Follow AGENTS.md. Do not use paid services or publish releases. Include offline test evidence.",
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("number", type=int)
    parser.add_argument("--start", action="store_true")
    parser.add_argument(
        "--profile", choices=["solver", "benchmark", "triage"], default="solver"
    )
    args = parser.parse_args()
    repo = json.loads(subprocess.check_output(["gh", "api", "repos/{owner}/{repo}"]))
    if not repo["private"] or not repo["permissions"]["push"]:
        raise SystemExit("Requires push access to a private repository")
    path = f"repos/{repo['full_name']}/issues/{args.number}"
    issue = json.loads(subprocess.check_output(["gh", "api", path]))
    payload = assignment(repo["full_name"], repo["default_branch"], issue, args.profile)
    print(issue["html_url"], json.dumps(payload, indent=2))
    if args.start:
        result = json.loads(
            subprocess.check_output(
                ["gh", "api", "--method", "POST", path + "/assignees", "--input", "-"],
                input=json.dumps(payload),
                text=True,
            )
        )
        if payload["assignees"][0] not in {a["login"] for a in result["assignees"]}:
            raise SystemExit("Copilot assignment was not accepted")


if __name__ == "__main__":
    main()
