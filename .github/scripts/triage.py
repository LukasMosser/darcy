"""Derive queue labels from live issue data. Never execute issue text."""

import json
import os
import re
import subprocess
from pathlib import Path

AREAS = {"numerics", "deck", "cuda", "benchmarks", "automation", "documentation"}
QUEUE = {"needs triage", "ready for agent", "needs evidence", "in progress"}


def transitions(issue):
    current = {label["name"] for label in issue["labels"]}
    managed = current & QUEUE
    wanted = set()
    if issue["state"] == "open":
        if issue["assignees"]:
            wanted.add("in progress")
        elif "needs evidence" in managed:
            wanted.add("needs evidence")
        elif "ready for agent" in managed:
            wanted.add("ready for agent")
        else:
            wanted.add("needs triage")
        if not current & AREAS:
            match = re.search(
                r"^### Area\s+([A-Za-z]+)\s*$", issue.get("body") or "", re.MULTILINE
            )
            if match and match[1].lower() in AREAS:
                wanted.add(match[1].lower())
    return sorted(wanted - current), sorted(managed - wanted)


def main():
    event = json.loads(Path(os.environ["GITHUB_EVENT_PATH"]).read_text())
    number = int(event["issue"]["number"])
    repo = os.environ["GITHUB_REPOSITORY"]
    path = f"repos/{repo}/issues/{number}"
    issue = json.loads(subprocess.check_output(["gh", "api", path]))
    if "pull_request" in issue:
        return
    add, remove = transitions(issue)
    if add:
        subprocess.run(
            [
                "gh",
                "api",
                "--silent",
                "--method",
                "POST",
                path + "/labels",
                "--input",
                "-",
            ],
            input=json.dumps({"labels": add}),
            text=True,
            check=True,
        )
    for label in remove:
        suffix = label.replace(" ", "%20")
        subprocess.run(
            ["gh", "api", "--silent", "--method", "DELETE", f"{path}/labels/{suffix}"],
            check=True,
        )


if __name__ == "__main__":
    main()
