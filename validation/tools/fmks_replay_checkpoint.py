"""Immutable ordered checkpoint journal for the opt-in paired-ray replay.

A committed file is a complete, validated ray, not a partial control result.
Same-filesystem hard links publish without overwrite. POSIX directories are
synced; Windows supports process-interruption recovery on NTFS, not a claim
of power-loss durability. Copy a stopped journal to independent storage.
"""
from contextlib import contextmanager
import hashlib
import json
import math
import os
from pathlib import Path

COUNTS = set("""unique_samples accepted_panels segments branch_roots branch_possible
grid_roots grid_possible sigma_windows sigma_evals route_evals grid_evals
route_vacuum route_fit edges native_emission_point_checks native_fit_samples
native_vacuum_samples native_transition_samples native_point_checks
window_bound_segments coalesced_clusters""".split())
NUMBERS = set("""source tau estimated_source_error estimated_tau_error terminal
window_source_upper window_tau_upper window_total_width coalesced_width
max_coalesced_width max_sigma_window max_grid_possible elapsed""".split())
CONTROLS = ("root_tol", "max_panel", "rtol", "max_ode_step")


def canonical(value):
    return (json.dumps(value, sort_keys=True, separators=(",", ":"),
                       allow_nan=False) + "\n").encode("utf-8")


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def file_sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_sealed(path):
    raw = path.read_bytes()
    item = json.loads(raw)
    if canonical(item) != raw:
        raise ValueError(f"noncanonical checkpoint: {path.name}")
    if type(item) is not dict or set(item) != {"value", "sha256"}:
        raise ValueError(f"invalid checkpoint envelope: {path.name}")
    value = item["value"]
    if item["sha256"] != digest(value):
        raise ValueError(f"checkpoint checksum mismatch: {path.name}")
    return value


def sync_directory(path):
    if os.name != "nt":
        fd = os.open(path, os.O_RDONLY)
        try:
            os.fsync(fd)
        finally:
            os.close(fd)


def publish(path, value):
    pending = path.with_name(path.name + ".pending")
    data = canonical({"value": value, "sha256": digest(value)})
    with pending.open("xb") as f:
        f.write(data)
        f.flush()
        os.fsync(f.fileno())
    # No overwrite even if a programming error attempts a second commit.
    os.link(pending, path)
    sync_directory(path.parent)
    pending.unlink()
    sync_directory(path.parent)


@contextmanager
def exclusive(root):
    # OS-held lock, released on process exit; keep the lock inode permanent.
    with (root / "writer.lock").open("a+b") as lock:
        lock.seek(0)
        if os.name == "nt":
            import msvcrt
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        else:
            import fcntl
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        try:
            yield
        finally:
            lock.seek(0)
            if os.name == "nt":
                msvcrt.locking(lock.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(lock, fcntl.LOCK_UN)


def validate_ray(ray, task, controls):
    if (type(ray) is not dict or set(ray) != {"row", "col", "results"}
            or type(ray["row"]) is not int or type(ray["col"]) is not int
            or [ray["row"], ray["col"]] != list(task)
            or type(ray["results"]) is not list
            or len(ray["results"]) != len(controls)):
        raise ValueError("checkpoint ray identity or control coverage mismatch")
    for result, expected in zip(ray["results"], controls):
        if type(result) is not dict or set(result) != COUNTS | NUMBERS | set(CONTROLS) | {"stop"}:
            raise ValueError("incomplete or rejected diagnostic control")
        if any(type(result[k]) not in (int, float) or result[k] != v
               for k, v in zip(CONTROLS, expected)):
            raise ValueError("checkpoint diagnostic controls changed")
        if result["stop"] not in ("capture", "escape"):
            raise ValueError("invalid diagnostic stop")
        if any(type(result[k]) is not int or result[k] < 0 for k in COUNTS):
            raise ValueError("invalid diagnostic counter")
        if any(type(result[k]) not in (int, float) or not math.isfinite(result[k])
               or result[k] < 0 for k in NUMBERS) or result["terminal"] <= 0:
            raise ValueError("invalid diagnostic numeric result")


class Journal:
    def __init__(self, root, manifest, tasks, controls):
        self.root = Path(root)
        self.manifest = manifest
        self.tasks = tasks
        self.controls = controls
        self.identity = digest(manifest)
        self.rays = []

    def path(self, index):
        return self.root / f"ray-{index:06d}.json"

    @contextmanager
    def open(self, *, resume):
        if not resume:
            self.root.mkdir()
        if not self.root.is_dir():
            raise ValueError("checkpoint directory missing")
        if self.root.is_symlink() or any(p.is_symlink() or not p.is_file()
                                         for p in self.root.iterdir()):
            raise ValueError("unexpected checkpoint entry")
        with exclusive(self.root):
            manifest_path = self.root / "manifest.json"
            if not resume:
                publish(manifest_path, self.manifest)
            if canonical(read_sealed(manifest_path)) != canonical(self.manifest):
                raise ValueError("checkpoint manifest mismatch")
            if self.rays:
                raise ValueError("journal instance already opened")
            allowed = {"writer.lock", "manifest.json", "manifest.json.pending"}
            for i in range(len(self.tasks)):
                p = self.path(i)
                allowed.update((p.name, p.name + ".pending"))
                if p.exists():
                    if i != len(self.rays):
                        raise ValueError("checkpoint contains noncontiguous rays")
                    value = read_sealed(p)
                    if (type(value) is not dict or set(value) != {"manifest", "index", "ray"}
                            or value["manifest"] != self.identity
                            or type(value["index"]) is not int or value["index"] != i):
                        raise ValueError("checkpoint ray provenance mismatch")
                    validate_ray(value["ray"], self.tasks[i], self.controls)
                    self.rays.append(value["ray"])
            entries = list(self.root.iterdir())
            if any(p.name not in allowed or not p.is_file() or p.is_symlink()
                   for p in entries):
                raise ValueError("unexpected checkpoint entry")
            # Discard only known uncommitted staging files, after all committed
            # records have been validated and while exclusively locked.
            for p in entries:
                if p.name.endswith(".pending"):
                    p.unlink()
            sync_directory(self.root)
            yield self

    def append(self, ray):
        index = len(self.rays)
        if index >= len(self.tasks):
            raise ValueError("checkpoint already complete")
        validate_ray(ray, self.tasks[index], self.controls)
        publish(self.path(index), {"manifest": self.identity, "index": index, "ray": ray})
        self.rays.append(ray)
