#!/usr/bin/env python3
"""Bounded native interruption/restore evidence for two frozen Gold controls.

This is optional developer verification, not runtime or astrophysical
validation. It never modifies an existing checkpoint or starts a production job.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import platform
import shutil
import subprocess
import tempfile
import time


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def timed_run(exe: Path, args: list[str], work: Path) -> tuple[bytes, float]:
    start = time.perf_counter()
    result = subprocess.run(
        [str(exe), *args], cwd=work, capture_output=True, timeout=120, check=True
    )
    return result.stdout, time.perf_counter() - start


def artifact_hashes(path: Path) -> dict[str, str]:
    return {p.name: sha(p) for p in sorted(path.iterdir())
            if p.name == "manifest.dat" or p.suffix == ".dat"}


def wait_for_release(operation):
    # Windows process termination can signal before pending I/O handles have
    # fully closed. Do not reopen/restart the job; wait briefly for release.
    deadline = time.monotonic() + 5
    while True:
        try:
            return operation()
        except PermissionError:
            if time.monotonic() >= deadline:
                raise
            time.sleep(0.02)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grite", required=True, type=Path)
    parser.add_argument("--workspace", required=True, type=Path,
                        help="Existing local/persistent parent for isolated evidence directory")
    parser.add_argument("--during-write", action="store_true",
                        help="Target a live pending batch; fail if no pending file survives termination")
    args = parser.parse_args()
    exe = args.grite.resolve(strict=True)
    root = Path(tempfile.mkdtemp(prefix="grite recovery evidence ",
                               dir=args.workspace.resolve(strict=True)))
    work = root / "work"
    clean = root / "clean work"
    work.mkdir()
    clean.mkdir()
    size, chunk = 8, 2  # bounded, not a scientific high-resolution render
    controls = [["gold", "--test", "1", "--size", str(size),
                 "--workers", "1", "--n-sub", str(sub)] for sub in (1, 2)]
    plan = root / "paired validation plan.json"
    plan.write_text(json.dumps({
        "schema_version": 1,
        "controls": controls,
        "engine_sha256": sha(exe),
        "batch_rays": chunk,
        "gates": {"each_control": "byte-exact native JSON uninterrupted vs resumed",
                  "required_interrupted_prefix": "at least two batches, less than full frame"},
    }, indent=2) + "\n", encoding="utf-8")
    pair = []
    for index, options in enumerate(controls):
        direct, direct_seconds = timed_run(exe, options, work)
        policy = ["--checkpoint-batch-rays", str(chunk),
                  "--checkpoint-validation-plan", str(plan)]
        full = root / f"complete {index}"
        complete, checkpoint_seconds = timed_run(
            exe, [*options, *policy, "--checkpoint-dir", str(full)], work
        )
        if complete != direct:
            raise RuntimeError("Complete checkpoint output changed native output")
        original = work / f"interrupted {index}"
        start = time.perf_counter()
        with (root / f"interrupted {index}.stdout").open("wb") as stdout, (
            root / f"interrupted {index}.stderr"
        ).open("wb") as stderr:
            proc = subprocess.Popen(
                [str(exe), *options, *policy, "--checkpoint-dir", str(original)],
                cwd=work, stdout=stdout, stderr=stderr,
            )
            try:
                deadline = time.monotonic() + 120
                threshold = original / f"batch-{chunk}-{2 * chunk}.dat"
                while proc.poll() is None and time.monotonic() < deadline:
                    if threshold.exists() and (not args.during_write or
                            any(original.glob("batch-*.dat.pending"))):
                        proc.kill()  # only our isolated child, not other jobs
                        break
                    time.sleep(0.001)
                if proc.poll() is None:
                    proc.kill()
                proc.wait(timeout=10)
            finally:
                if proc.poll() is None:
                    proc.kill()
                    proc.wait()
        interrupted_seconds = time.perf_counter() - start
        hashes = artifact_hashes(original)
        batch_count = len(hashes) - 1
        if (proc.returncode == 0 or not 2 <= batch_count < size * size // chunk
                or (root / f"interrupted {index}.stdout").stat().st_size):
            raise RuntimeError("Did not observe bounded interrupted process with valid prefix")
        pending = sorted(p.name for p in original.glob("*.pending"))
        if args.during_write and not any(p.startswith("batch-") for p in pending):
            raise RuntimeError("Publication won the race: no pending batch survived (retry test)")
        restored = clean / original.name
        restored.mkdir()
        # A live OS lock is not a checkpoint. Include pending artifacts only
        # to exercise recovery; a normal backup may omit them.
        for name in [*hashes, *pending]:
            wait_for_release(lambda: shutil.copy2(original / name, restored / name))
        if artifact_hashes(restored) != hashes:
            raise RuntimeError("Backup verification failed")
        wait_for_release(lambda: original.rename(work / f"retired {index}"))
        resumed, resume_seconds = timed_run(
            exe, [*options, *policy, "--checkpoint-dir", str(restored),
                  "--checkpoint-mode", "resume"], clean
        )
        after = artifact_hashes(restored)
        if resumed != direct or any(after[k] != v for k, v in hashes.items()):
            raise RuntimeError("Resume mismatch or immutable committed batch rewritten")
        replay, replay_seconds = timed_run(
            exe, [*options, *policy, "--checkpoint-dir", str(restored),
                  "--checkpoint-mode", "resume"], clean
        )
        if replay != direct:
            raise RuntimeError("Complete replay mismatch")
        (root / f"control {index}.json").write_bytes(resumed)
        pair.append({
            "control": options, "exit_code_on_kill": proc.returncode,
            "rays_committed_before_kill": batch_count * chunk,
            "pending_files_after_kill": pending,
            "output_sha256": hashlib.sha256(direct).hexdigest(),
            "direct_seconds": direct_seconds, "checkpoint_seconds": checkpoint_seconds,
            "interrupted_seconds": interrupted_seconds, "resume_seconds": resume_seconds,
            "complete_replay_seconds": replay_seconds,
            "immutable_prior_batches": batch_count, "exact_native_output": True,
        })
    report = {
        "scope": "bounded Gold checkpoint recovery; no observational claim",
        "platform": platform.platform(), "engine_sha256": sha(exe),
        "targeted_pending_write": args.during_write,
        "plan_sha256": sha(plan), "controls": pair,
    }
    result_path = root / "report.json"
    result_path.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(result_path)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
