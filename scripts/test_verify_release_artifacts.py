import hashlib
from pathlib import Path
import tempfile
import unittest
import zipfile

from verify_release_artifacts import PLATFORMS, verify

REV = "a" * 40
RUN = "12345"


def fixture(root, *, revision=REV, omit=None):
    for os_name, runner in PLATFORMS.items():
        if os_name == omit:
            continue
        folder = root / ("grite-native-" + runner)
        folder.mkdir()
        package = folder / f"grite-{os_name}-X64.zip"
        with zipfile.ZipFile(package, "w") as archive:
            archive.writestr("./build-provenance.txt",
                             f"source_commit={revision}\npr_head={revision}\nrun_id={RUN}\nos={os_name}\narch=X64\nconfiguration=Release\n")
            archive.writestr("./include/grite/version.hpp", "header")
            archive.writestr("./bin/grite.exe" if os_name == "Windows" else "./bin/grite", "binary")
        (folder / (package.name + ".sha256")).write_text(
            hashlib.sha256(package.read_bytes()).hexdigest() + "  " + package.name)


class VerifyRelease(unittest.TestCase):
    def test_all_three_correct(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture(root)
            verify(root, REV, RUN)

    def test_missing_platform(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture(root, omit="Windows")
            with self.assertRaises(AssertionError):
                verify(root, REV, RUN)

    def test_wrong_revision(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture(root, revision="b" * 40)
            with self.assertRaises(AssertionError):
                verify(root, REV, RUN)

    def test_modified_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fixture(root)
            checksum = next(root.rglob("*.sha256"))
            checksum.write_text("0" * 64 + "  " + checksum.name.removesuffix(".sha256"))
            with self.assertRaises(AssertionError):
                verify(root, REV, RUN)


if __name__ == "__main__":
    unittest.main()
