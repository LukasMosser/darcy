"""Reconcile Darcy's own labels and optional GitHub rulesets via the operator's gh session."""

import argparse
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def api(repo, resource, method="GET", payload=None):
    args = ["gh", "api", "--method", method, f"repos/{repo}{resource}"]
    if payload is not None:
        args.extend(["--input", "-"])
    response = subprocess.run(
        args,
        input=json.dumps(payload) if payload is not None else None,
        text=True,
        stdout=subprocess.PIPE,
        check=True,
    )
    return json.loads(response.stdout) if response.stdout.strip() else None


def reconcile(repo, apply, rules):
    metadata = api(repo, "")
    if metadata["full_name"].lower() != repo.lower() or not metadata["private"]:
        raise SystemExit("Expected the specified private repository")
    labels = {label["name"]: label for label in api(repo, "/labels?per_page=100")}
    for name, (color, description) in json.loads(
        (ROOT / "labels.json").read_text()
    ).items():
        if name not in labels:
            print("Create label", name)
            if apply:
                api(
                    repo,
                    "/labels",
                    "POST",
                    {"name": name, "color": color, "description": description},
                )
    if not rules:
        return
    existing = {rule["name"]: rule for rule in api(repo, "/rulesets?per_page=100")}
    for path in sorted((ROOT / "rulesets").glob("*.json")):
        rule = json.loads(path.read_text())
        current = existing.get(rule["name"])
        endpoint = "/rulesets"
        if current:
            if current["source"].lower() != repo.lower():
                raise SystemExit("Cannot replace inherited policy")
            endpoint += f"/{current['id']}"
        print("Update" if current else "Create", rule["name"])
        if apply:
            api(repo, endpoint, "PUT" if current else "POST", rule)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True)
    parser.add_argument("--apply", action="store_true")
    parser.add_argument("--rules", action="store_true")
    options = parser.parse_args()
    reconcile(options.repo, options.apply, options.rules)
