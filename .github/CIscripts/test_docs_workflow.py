import os
import subprocess
import tempfile
import unittest
from pathlib import Path

import yaml


WORKFLOW = Path(__file__).resolve().parents[1] / "workflows/Docs.yml"


class RevisionGuardTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        steps = yaml.safe_load(WORKFLOW.read_text())["jobs"]["assemble"]["steps"]
        cls.guard = next(step for step in steps if step.get("id") == "revision")
        cls.following_steps = steps[steps.index(cls.guard) + 1:]

    def check_revision(self, ref, revision, head, exit_code=0):
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "output"
            environment = {
                **os.environ,
                "GITHUB_REF": ref,
                "GITHUB_SHA": revision,
                "GITHUB_OUTPUT": str(output),
                "TEST_HEAD": head,
                "TEST_GIT_EXIT": str(exit_code),
            }
            script = (
                'git() { printf "%s\\trefs/heads/develop\\n" "$TEST_HEAD"; '
                'return "$TEST_GIT_EXIT"; }\n' + self.guard["run"]
            )
            result = subprocess.run(
                ["bash", "-e", "-o", "pipefail", "-c", script],
                env=environment, capture_output=True, text=True,
            )
            return result, output.read_text() if output.exists() else ""

    def test_current_develop_revision_is_published(self):
        result, output = self.check_revision("refs/heads/develop", "new", "new")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(output, "publish=true\n")

    def test_older_develop_build_finishing_later_is_skipped(self):
        self.check_revision("refs/heads/develop", "new", "new")
        result, output = self.check_revision("refs/heads/develop", "old", "new")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(output, "publish=false\n")
        self.assertIn("Skipping superseded", result.stdout)

    def test_tag_snapshots_do_not_query_develop(self):
        for tag in ("v3.0.0", "docs-test"):
            result, output = self.check_revision(f"refs/tags/{tag}", "old", "new", 1)
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertEqual(output, "publish=true\n")

    def test_remote_lookup_failure_stops_deployment(self):
        result, output = self.check_revision("refs/heads/develop", "new", "", 2)
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(output, "")

    def test_every_publishing_step_checks_revision(self):
        self.assertTrue(self.following_steps)
        for step in self.following_steps:
            with self.subTest(step=step["name"]):
                self.assertIn("steps.revision.outputs.publish == 'true'", step["if"])

    def test_development_and_release_deployments_pass_the_doxygen_artifact(self):
        steps = yaml.safe_load(WORKFLOW.read_text())["jobs"]["assemble"]["steps"]
        assemble = next(step for step in steps if step["name"] == "Assemble versioned site")
        script = 'python3() { printf "%s\\n" "$@"; }\n' + assemble["run"]
        for version in ("develop", "v3.0.0", "v3.0.0-rc.1", "docs-test"):
            with self.subTest(version=version):
                result = subprocess.run(
                    ["bash", "-e", "-o", "pipefail", "-c", script],
                    env={**os.environ, "DOCS_VERSION": version, "PRESERVE_LEGACY": "false"},
                    capture_output=True, text=True, check=True,
                )
                self.assertEqual("--doxygen-source" in result.stdout, version != "docs-test")

    def test_release_deployments_require_the_doxygen_job_and_artifact(self):
        jobs = yaml.safe_load(WORKFLOW.read_text())["jobs"]
        self.assertIn("startsWith(github.ref, 'refs/tags/v')", jobs["doxygen"]["if"])
        self.assertIn("needs.doxygen.result == 'success'", jobs["assemble"]["if"])
        download = next(step for step in jobs["assemble"]["steps"]
                        if step["name"] == "Download Doxygen documentation")
        self.assertIn("startsWith(github.ref, 'refs/tags/v')", download["if"])
        self.assertEqual(download["with"]["name"], "DocumentationHTML")

    def test_artifact_is_published_in_a_separate_job_per_attempt(self):
        workflow = yaml.safe_load(WORKFLOW.read_text())
        assemble = workflow["jobs"]["assemble"]
        deploy = workflow["jobs"]["deploy"]
        upload = next(step for step in assemble["steps"]
                      if step["name"] == "Upload complete GitHub Pages site")
        artifact = upload["with"]["name"]
        self.assertIn("github.run_id", artifact)
        self.assertIn("github.run_attempt", artifact)
        self.assertEqual(deploy["needs"], "assemble")
        self.assertEqual(deploy["if"], "needs.assemble.outputs.publish == 'true'")
        self.assertEqual(assemble["outputs"]["publish"], "${{ steps.revision.outputs.publish }}")
        self.assertEqual(assemble["outputs"]["artifact_name"], artifact)
        self.assertEqual(
            deploy["steps"][0]["with"]["artifact_name"],
            "${{ needs.assemble.outputs.artifact_name }}",
        )
        self.assertEqual(workflow["concurrency"]["queue"], "max")


if __name__ == "__main__":
    unittest.main()
