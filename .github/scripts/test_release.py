"""Release guardrails without network access or a live GitHub token."""
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

import release


class ReleaseTests(unittest.TestCase):
    def test_candidates_are_separate_from_production(self):
        release.validate_tag("v1.0.0-rc.1", "1.0.0-rc.1")
        for tag in ("v1.0.0", "v1.0.1", "v2.0.0", "v1.0.0-rc.0", "v1.0.0-rc.01",
                    "v1.0.0-rc.1+build", "v1.0.0-rc.1; id"):
            with self.subTest(tag=tag), self.assertRaises(ValueError):
                release.validate_tag(tag, tag[1:])
        with self.assertRaises(ValueError):
            release.validate_tag("v1.0.0-rc.1", "1.0.0")

    def test_only_tag_for_current_version(self):
        release.validate_tag("v0.1.0", "0.1.0")
        for value in ("", "0.1.0", "v0.1.1", "v0.01.0", "v0.1.0-rc1", "v0.1.0\n", "v0.1.0; id"):
            with self.subTest(tag=value), self.assertRaises(ValueError):
                release.validate_tag(value, value[1:] if value != "v0.1.1" else "0.1.0")

    def test_only_successful_push_to_main_for_exact_commit(self):
        sha = "e" * 40
        success = dict(head_sha=sha, status="completed", conclusion="success")

        def check(head=sha, runs=(success,), refs=()):
            responses = {
                "git/ref/heads/main": {"object": {"sha": head}},
                f"actions/workflows/verify.yml/runs?branch=main&event=push&head_sha={sha}&per_page=1":
                    {"workflow_runs": runs},
                "git/matching-refs/tags/v0.1.0": refs,
            }

            def output(cli, cmd, endpoint):
                self.assertEqual((cli, cmd), ("gh", "api"))
                return json.dumps(responses[endpoint.removeprefix("repos/owner/repo/")])

            with patch.object(release, "output", output):
                release.check_remote("owner/repo", sha, "v0.1.0")

        check(refs=[{"ref": "refs/tags/v0.1.0-rc1"}])
        for args in ({"head": "new"}, {"runs": []}, {"runs": [dict(success, status="queued")]},
                     {"runs": [dict(success, conclusion="failure")]},
                     {"runs": [dict(success, head_sha="old")]},
                     {"refs": [{"ref": "refs/tags/v0.1.0"}]}):
            with self.subTest(args=args), self.assertRaises(ValueError):
                check(**args)

    def test_checksums_require_complete_asset_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            for target, ext in release.TARGETS.items():
                with self.assertRaises(ValueError):
                    release.checksums(folder, "v0.1.0")
                (folder / f"rumbal-v0.1.0-{target}.{ext}").write_bytes(target.encode())
            for name in release.companion_names("v0.1.0"):
                with self.assertRaises(ValueError):
                    release.checksums(folder, "v0.1.0")
                (folder / name).write_bytes(name.encode())
            names = sorted(folder.iterdir())
            release.checksums(folder, "v0.1.0")
            self.assertEqual((folder / "SHA256SUMS").read_text().splitlines(), [
                f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}" for p in names])
            with self.assertRaises(ValueError):
                release.checksums(folder, "v0.1.0")

    def test_downloads_match_the_checkout_and_contain_all_examples(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            tag = release.release_tag()
            release.companions(folder, tag)
            bundle, guide, notebook = release.companion_names(tag)
            for standalone, source in ((guide, release.GUIDE), (notebook, release.NOTEBOOK)):
                data = (folder / standalone).read_bytes()
                self.assertEqual(data, (release.ROOT / source).read_bytes())
                self.assertIn(tag.encode(), data)
            tracked = release.output("git", "ls-files", "--", "examples/", "native/examples/").splitlines()
            with zipfile.ZipFile(folder / bundle) as archive:
                prefix = Path(bundle).stem + "/"
                for name in tracked:
                    self.assertEqual(archive.read(prefix + name), (release.ROOT / name).read_bytes())
                self.assertNotIn(prefix + "build.json", archive.namelist())
                self.assertFalse(any("__pycache__" in name for name in archive.namelist()))

    def test_missing_or_stale_extracted_guide_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / release.GUIDE
            with self.assertRaisesRegex(ValueError, "index.html"):
                release.verify_sources(root, [release.GUIDE])
            path.parent.mkdir(parents=True)
            path.write_text("stale")
            with self.assertRaisesRegex(ValueError, "index.html"):
                release.verify_sources(root, [release.GUIDE])
