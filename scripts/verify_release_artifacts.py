"""Validate exactly the native CI install artifacts for an immutable release."""
from __future__ import annotations

import hashlib
from pathlib import Path
import sys
import zipfile

PLATFORMS = {"Linux": "ubuntu-latest", "Windows": "windows-latest", "macOS": "macos-latest"}


def verify(root: Path, revision: str, run_id: str) -> None:
    expected = {"grite-native-" + runner for runner in PLATFORMS.values()}
    assert {p.name for p in root.iterdir()} == expected, "Missing or unexpected platform artifact"
    for os_name, runner in PLATFORMS.items():
        folder = root / ("grite-native-" + runner)
        packages = list(folder.glob("*.zip"))
        assert len(packages) == 1
        package = packages[0]
        assert package.name.startswith(f"grite-{os_name}-")
        checksum = folder / (package.name + ".sha256")
        assert {p.name for p in folder.iterdir()} == {package.name, checksum.name}
        fields = checksum.read_text().split()
        assert len(fields) == 2 and fields[1] == package.name
        assert hashlib.sha256(package.read_bytes()).hexdigest() == fields[0].lower()
        with zipfile.ZipFile(package) as archive:
            assert archive.testzip() is None, "Corrupt native package"
            names = {name.removeprefix("./"): name for name in archive.namelist()}
            provenance = dict(
                line.split("=", 1)
                for line in archive.read(names["build-provenance.txt"]).decode().splitlines()
                if "=" in line
            )
            assert provenance["source_commit"] == provenance["pr_head"] == revision
            assert provenance["run_id"] == run_id
            assert provenance["os"] == os_name
            assert provenance["configuration"] == "Release"
            assert package.name == f"grite-{os_name}-{provenance['arch']}.zip"
            assert "include/grite/version.hpp" in names
            exe = "bin/grite.exe" if os_name == "Windows" else "bin/grite"
            assert exe in names
        print(f"Verified {package.name} ({fields[0]})")


if __name__ == "__main__":
    verify(Path(sys.argv[1]), sys.argv[2], sys.argv[3])
