"""Check offline release failure paths without publishing or building binaries."""

import hashlib
import runpy
import tempfile
import tomllib
import unittest
import zipfile
from pathlib import Path

package = runpy.run_path(".github/scripts/package.py")


class Release(unittest.TestCase):
    def test_missing_extra_or_changed_contents_fail_before_execution(self):
        files = {"history.DATA": package["history_example"]()}
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "trial.zip"
            for bad in [{}, files | {"extra": b""}, {"history.DATA": b"truncated"}]:
                with zipfile.ZipFile(archive, "w") as z:
                    for name, data in bad.items():
                        z.writestr(name, data)
                with self.assertRaisesRegex(SystemExit, "ZIP content|extracted file"):
                    package["exercise"](archive, files, {})

    def test_inventory_names_the_actual_platform_binary_and_archive(self):
        metadata = tomllib.loads(Path("Cargo.toml").read_text())["package"]
        binary = {"darcy.exe": b"test content"}
        with tempfile.TemporaryDirectory() as tmp:
            archive = Path(tmp) / "trial.zip"
            with zipfile.ZipFile(archive, "w") as z:
                z.writestr("darcy.exe", binary["darcy.exe"])
            bill = package["sbom"](archive, {"rustc": "rustc 1.92.0"}, metadata, binary)
            for item, contents in (
                (bill["metadata"]["component"], archive.read_bytes()),
                (
                    next(c for c in bill["components"] if c["name"] == "darcy.exe"),
                    binary["darcy.exe"],
                ),
            ):
                self.assertEqual(
                    item["hashes"],
                    [
                        {
                            "alg": "SHA-256",
                            "content": hashlib.sha256(contents).hexdigest(),
                        }
                    ],
                )
