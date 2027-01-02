# Resumable native ray batches

Long renders should not depend on the survival of a scratch workspace. GRITE
can persist completed, independent ray batches via the standalone CLI. This
is an opt-in execution layer; it does not change camera geometry, ray launch,
transfer controls, numerical thresholds, or the existing result JSON.

The following commands support checkpointing: gold, riaf, jet, grmhd,
polarized-riaf, polarized-grmhd, polarized-thin-disc and trace-batch.
Portable run files for gold, riaf, grmhd and trace-batch accept the same
checkpoint options after the file argument, outside the v1 run-file schema.

## Start, stop, recover

Choose a **new empty directory on verified persistent storage**; the parent
directory must already exist. For example, on a local/mounted volume:

~~~sh
grite gold --test 1 --size 8 --workers 2 \
  --checkpoint-dir "/persistent disk/gold control" --checkpoint-batch-rays 8
~~~

To stop at an orderly checkpoint (for example, before a scheduled time limit)
add --checkpoint-limit-batches N. Exit 4 means incomplete by design; no
partial image or successful JSON is printed. A killed process may leave an
incomplete pending batch. Ordinary numeric or storage failures remain
nonzero errors. An unresolved ray or failed computation does not publish its
batch; already committed batches are preserved.

Restore the exact same executable and inputs, and resume with the same
physics arguments, batch size and checkpoint directory:

~~~sh
grite gold --test 1 --size 8 --workers 2 \
  --checkpoint-dir "/persistent disk/gold control" --checkpoint-batch-rays 8 \
  --checkpoint-mode resume
~~~

A complete checkpoint can be replayed without tracing again. Only exit 0
with the complete normal result object represents completion. A mismatched
engine/input/configuration, missing internal batch, overlapping/out-of-order
indices, failed hash, or unexpected directory contents is an error; there
is no silent ray filling or relaxed validation. The final absent suffix
is recomputed, not assumed valid. A new run refuses a nonempty directory;
resume refuses one without the manifest. Choose a new directory after a
configuration change. If a crash happens before the initial manifest is
committed, start a new empty directory; there should be no completed rays.

The manifest includes the engine version, revision (possibly unknown),
SHA-256 of the actual running binary, command, full explicit CLI argument
map (including physical parameters and worker count), ordered ray count
and batch size, portable run-file digest when applicable, and SHA-256 of
exact consumed native snapshot/directions bytes. Defaults are bound by
the binary digest; even otherwise equivalent alternate numeric spellings,
worker count, binary rebuilds, or argument changes are intentionally not
accepted. The binary digest does not pin dynamic system libraries or CPU
implementation; keep a compatible runtime/system environment too. Recovery
comparisons were performed on the same platform, not cross-architecture.
For relocation, preserve the exact portable run file and relative
assets, or use direct CLI relative input paths preserved in the new
environment. No credentials belong in run arguments, filenames or plans.

If using checkpointing for a paired validation, freeze a plan file with
all reference/control configurations and gates **before** inspecting any
result. Pass the same --checkpoint-validation-plan FILE to each independent
checkpoint directory and preserve the exact plan bytes in the backup.
The manifest binds its SHA-256 to every batch. The CLI verifies identity, not
the physical meaning or satisfaction of gates; the validation runner must
still execute and assess every control individually. No shared directory
or skipped control constitutes a valid pair.

## Durable storage and verified backup

Each batch has a fixed half-open global index range, a manifest digest,
payload SHA-256, and one explicitly indexed record per ray. Scalar records
retain intensity, optical depth and stop; polarized records retain all
native CLI Stokes/optical-depth/step/stop or disc-hit diagnostics;
trace-batch retains its resolved ray class, angles, frequency and nulls.
The output is reconstructed in canonical order; native computation still
uses the original global camera ray coordinates. These are CLI output
records, not serialized integrator internals or per-ray dense histories.

The CLI acquires an OS-released single-writer lock for the folder. A batch
is written to a .pending file in the same directory, flushed, then published
without replacing an existing immutable batch. On POSIX publication uses a
same-filesystem hard link plus directory sync; on Windows it uses a
non-replacing, write-through move after flushing. Leftover pending bytes
never count as completed. The manifest is published the same way; if its
committed name is valid, a leftover pending name is harmless (but a pending
manifest by itself never permits resume).

Use a filesystem that supports these atomic/flush/locking operations
(e.g., local NTFS/ext4). For other mounted filesystems verify semantics
first; unsupported operations or storage failures fail closed. Do not run
two writers in one checkpoint directory. These operations protect against
normal process interruption; no software can guarantee a drive, cloud
workspace, filesystem or device will survive deletion, hardware failure
or every power-loss scenario.

Keep the active checkpoint on persistent storage outside the disposable
workspace. Keep a separate verified backup on an independent physical
volume/host as well: stop the job at a batch boundary (or ensure no writer
is active), copy the manifest, committed batch files, exact binary,
run/asset files and any validation plan into a fresh directory. Compare
SHA-256 of each copied manifest/input/batch against its source before
declaring the backup valid. The inactive .lock and pending files may be
omitted; committed files must not be omitted selectively. For example:

~~~powershell
# Run after the writer exits. Select existing independent backup storage.
$source = 'D:\persistent\gold control'
$backup = 'E:\verified backup\gold control'
New-Item -ItemType Directory -Path $backup -ErrorAction Stop | Out-Null
Get-ChildItem -LiteralPath $source -File | Where-Object {
    $_.Name -eq 'manifest.dat' -or $_.Name -like 'batch-*.dat'
} | ForEach-Object {
    $dest = Join-Path $backup $_.Name
    Copy-Item -LiteralPath $_.FullName -Destination $dest -ErrorAction Stop
    if ((Get-FileHash -LiteralPath $_.FullName).Hash -ne
        (Get-FileHash -LiteralPath $dest).Hash) { throw "Backup hash mismatch" }
}
~~~

Copy the exact executable, inputs and plan separately with the same hash
verification. Keep the original until recovery is verified on the copy.
No credential-handling, automatic cloud upload or vendor-specific storage
service is part of GRITE. Resume in a fresh working directory with the
backup path and same physics arguments. Record the storage destination
and checkpoint cadence in the external experiment plan.

Default batch size is 64 rays; tune it before starting to balance per-batch
flush overhead against work lost (at most the uncommitted current batch,
plus time since the last separately verified backup if the primary storage
is lost). For expensive rays choose a small batch aligned with the worker
count and expected recovery time, not an arbitrarily huge batch.

## Bounded verification

The native tests compare the entire result, not only image appearance:
two independent Gold n-sub controls are separately interrupted and resumed
from copied checkpoints, a manufactured truncated pending write is ignored,
and checksum/index/manifest, gap/overlap/input mismatch and storage error
cases reject. Separate native trace-batch, RIAF, polarized thin-disc and
portable GRMHD recovery compare exact output. A relocated installed CLI
runs the same controls. These tests validate execution behavior, not a
new astrophysical model or observational fit.

There is also an optional standard-library Python driver to test a real
process kill on a small 8 x 8 Gold render, with a frozen paired-control
plan, hash-verified backup and timing measurements:

~~~sh
python validation/tools/verify_checkpoint_recovery.py \
  --grite /absolute/path/to/grite --workspace /persistent/existing-directory
~~~

Add --during-write to specifically target a live pending write; the driver
requires a pending batch to survive process termination (an OS scheduling
race may require retry). The driver uses a new isolated output directory,
kills only its own bounded process, verifies both controls independently,
and records machine-readable evidence. This optional driver is not a
runtime requirement.

## Opt-in FMKS whole-ray research replay

The validation-only Python binding runner is separate from the installed
native CLI checkpoint format. For the exact locally available training
snapshot, run from a qualified reference environment, with
`PYTHONPATH` set to the checkout's `validation/python` and the opt-in native
diagnostic binding built:

```sh
python validation/tools/replay_fmks_adaptive_rays.py SNAPSHOT REPORT.json \
  --full16 --checkpoint-dir CHECKPOINT --limit-rays 2
python validation/tools/replay_fmks_adaptive_rays.py SNAPSHOT REPORT.json \
  --full16 --checkpoint-dir CHECKPOINT --resume --limit-rays 2
```

Choose a **new** directory on a verified local filesystem with hard-link
support. The optional limit stops after N newly committed rays (exit 4 if
incomplete); omit it to finish the selected or full16 replay. An explicit
`--full128` selects all 16,384 row-major pixels on the same pinned MAD
05500 camera/plasma recipe, with the same two complete numerical controls
as full16. It requires both a checkpoint directory and a positive
`--limit-rays` on every invocation; it is not a production render mode.
`--full16` and `--full128` are mutually exclusive, and their manifest
identities differ. Qualify the storage, immutable inputs, and restart
before any costly full-grid work. Preserve the same build, Python executable
and dependency environment, controls, worker count, and exact snapshot
bytes. The manifest binds those identifiers and reference/runner source
hashes; dependency versions alone do not certify identical external
shared-library binaries. Each immutable record contains the complete
ordered controls for one ray, with a canonical JSON checksum and manifest
identity. No incomplete or rejected ray is counted as committed. Only a
complete full16 or full128 result calculates the existing whole-image comparison
metrics; a rejection is retained in REPORT.json and a valid prefix remains
resumable. Do not reuse REPORT.json if it must retain earlier failure
evidence. The journal, not the mutable report, is authoritative.

Stop all workers before copying the journal and independently verify the
committed file hashes in the backup. Restore on the same qualified numerical
environment. The implementation synchronizes file content and POSIX
directory entries, validates committed records under an OS writer lock,
and handles abandoned staging files without overwriting a commit. Windows
process interruption is supported on NTFS; power-loss durability and
remote/filesystem-specific semantics are not certified here. This is
execution recovery, not scientific acceptance of the M87 model. No external
snapshot is downloaded or bundled.
