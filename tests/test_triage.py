import runpy
import unittest
from pathlib import Path

transitions = runpy.run_path(
    str(Path(__file__).resolve().parents[1] / ".github/scripts/triage.py")
)["transitions"]


class TriageTest(unittest.TestCase):
    def plan(self, *labels, state="open", assigned=False, area="CUDA"):
        return transitions(
            {
                "labels": [{"name": x} for x in labels],
                "state": state,
                "assignees": ["owner"] if assigned else [],
                "body": f"### Area\r\n\r\n{area}\r\n\r\n### Next\n",
            }
        )

    def test_intake(self):
        self.assertEqual(self.plan("bug"), (["cuda", "needs triage"], []))
        self.assertEqual(self.plan("cuda", "needs triage"), ([], []))
        self.assertEqual(self.plan(area="ready for agent"), (["needs triage"], []))
        self.assertEqual(self.plan(area="$(uname)"), (["needs triage"], []))

    def test_handoff(self):
        self.assertEqual(
            self.plan("cuda", "needs triage", "ready for agent"), ([], ["needs triage"])
        )
        self.assertEqual(
            self.plan("deck", "ready for agent", assigned=True),
            (["in progress"], ["ready for agent"]),
        )
        self.assertEqual(
            self.plan("deck", "in progress"), (["needs triage"], ["in progress"])
        )
        self.assertEqual(
            self.plan("deck", "in progress", state="closed"), ([], ["in progress"])
        )


class HandoffTest(unittest.TestCase):
    def test_assignment_requires_curated_issue(self):
        assignment = runpy.run_path(
            str(Path(__file__).resolve().parents[1] / ".github/scripts/handoff.py")
        )["assignment"]
        issue = {
            "labels": [{"name": "ready for agent"}],
            "state": "open",
            "assignees": [],
        }
        payload = assignment("a/b", "main", issue, "solver")
        self.assertEqual(payload["agent_assignment"]["target_repo"], "a/b")
        for changes in (
            {"labels": []},
            {"state": "closed"},
            {"pull_request": {}},
            {"assignees": ["bot"]},
            {"labels": [*issue["labels"], {"name": "needs evidence"}]},
        ):
            with self.assertRaises(ValueError):
                assignment("a/b", "main", dict(issue, **changes), "solver")
