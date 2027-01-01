# Native DB5 revision prototype

Open an **immutable** DB5 baseline and a private journal with
`db_revision_open` (see `rt/db_revision.h`). Keep the pair together.
Revision zero refers to the original database. Ordinary directory lookup
and external record reads use the private view. Treat the view as read-only
outside the revision API. Serialize access, including reads, and release
the view with `db_close`.

1. Obtain a session stamp with `db_stamp_get`, then call `db_revision_begin`.
2. Stage changes with `db_batch_stage`, publish with `db_batch_commit` and
   release the batch and receipt as usual.
3. Record the head returned by `db_revision_info`. For undo, look up the
   parent and check it out with a fresh stamp. For redo, check out the saved
   child. Editing an earlier revision preserves the previous descendants.
   Revision IDs belong to the journal. Session stamps guard against stale
   writes within a live session.
4. Use `db_revision_export` with a new filename to create a standalone DB5
   snapshot. Export leaves the baseline and history intact.

The parallel librt calls are always available. Configure with
`-DBRLCAD_ENABLE_GED_REVISIONS=ON` to allow the libged isolation planner to
edit an explicitly opened revision view and navigate its history. The
default is OFF. Both configurations use the existing transaction paths for
ordinary handles. The same switch enables command preparation.

## Writer ownership

One live revision database permits one logical writer. Calls on that
database still require caller serialization. The reservation spans user
interaction and does not block or wait. A competing begin, checkout,
root command view or pack installation returns DB_BATCH_BUSY. Read-only
snapshots see the committed head. Independent working copies have
independent writers, even when they read the same immutable baseline.

The ordinary begin and view-open calls reserve automatically. Savepoints
inherit the same owner through their parent view. A prepared batch holds
the reservation even after the last private view closes. Close all views
before committing. Free an abandoned batch, including after staging errors.
An attempted publication releases the batch reservation after notification.

Use db_revision_writer_acquire for a draft spanning multiple calls. Pass
the opaque handle to db_revision_begin_owned or ged_isolation_apply_owned.
Only one child batch may be outstanding. Use db_revision_checkout_owned
for compensating rollback. Free the reservation after acceptance or
rejection. db_revision_writer_id is for diagnostics only. A numeric ID,
thread identity or separate database handle cannot authorize nested writes.
Keep the source alive throughout and retain stamp checks on deferred work.

## Command transactions

Use `ged_revision_commands` to enumerate the compiled transaction rules.
`ged_revision_command` tests standalone command names. For mixed command
families and option restrictions check `ged_revision_accepts(argc, argv)`.
For example, `bot flip mesh.s` can be staged, while `bot dump` and
file-driven `mvall` cannot. Only canonical subcommand-first BoT forms
match. Plugin availability and operand validation remain GED's responsibility.
A disabled build returns an empty catalog and refuses all preparation.

Arguments are privately copied because some handlers tokenize paths or
replace argument pointers. In a disposable command view, `killrefs`
writes only changed combinations. Dry runs and nested dry runs leave
the source and history unchanged.

Pass a null-terminated argument
array to `ged_revision_prepare`. It creates a disposable GED context with its
own directory and borrows unchanged record offsets from the current view.
A write allocates a private record even for same-size replacements. A
deletion drops only the private directory entry. Synchronous nested calls
share this context. On error or GED_MORE the entire attempt is discarded.
For GED_MORE retry with the complete argument list. Only DB5 changes are
transferred. Scripts, subprocesses and display effects are outside the API.

A successful change returns a pending batch. Inspect its borrowed changes
with `db_revision_preview`, then commit and release the receipt and batch,
or free the batch to cancel. Commands with no changes return no batch.
The source must stay open and stable during preparation. A stale prepared
batch cannot commit. Ordinary `ged_exec` has unchanged semantics.

## Storage limits

A single writer appends checksummed frames containing a parent and changed
DB5 records. A deletion stores a tombstone. A checkout appends a 32-byte
head move. Publication follows successful journal sync. A failed append
attempts to truncate to the previous boundary. A damaged tail requires
recovery and is never automatically discarded.

Use trusted local files and serialize readers and writers. Opening scans
the baseline and journal and initializes reference counts. The format is
experimental. Concurrent editing is unsupported. Exact replacement of `_GLOBAL`
updates the cached title, units, region colors and timestamp policy on
publication and checkout. Deleting the global record is prohibited.

## Reference updates and storage

For same-type replacements in a stable namespace, ordinary geometry has
no outgoing database references. Combination edits subtract the old leaves
and add the new leaves in a private count table before publication. Adding
or deleting names, changing types, inverse batches, submodel paths, edits
to reference-bearing primitives and full reference callback cycles use the
complete graph. The optimization only applies to explicit revision views.

A revision directory stores offsets into either the baseline or the journal.
Use librt reads. An offset past baseline EOF is meaningful only in its view.
Committed payloads have no resident directory cache. Replay installs one
record at a time. The history index, directory, largest frame, active batch
(including a multi-record checkout) and any retained receipts still require
memory. Use the batch byte limit to constrain staged data and release
receipts when navigating by revision ID.

## Live compaction

For an open single-writer view, pass the furthest redo revision (or the
head when there is no redo) to `db_revision_measure`. The tip must descend
from the current head. The difference between `bytes` and `retained_bytes`
counts obsolete commits and redundant head moves. A new journal keeps the
entire path from revision zero through the tip, with a final checkout if
the current head precedes the tip.

1. On the owner thread call `db_revision_pack_begin` with that tip and a
   fresh private absolute path. This snapshots frame offsets and a stamp.
2. Call `db_revision_pack_run` once on a worker or synchronously. It reads
   the immutable prefix using an independent stream, verifies checksums,
   rewrites parent IDs, syncs the new file and re-reads its index. The owner
   may continue editing. Keep the document and both files alive.
3. After the worker finishes call `db_revision_pack_install` on the owner
   thread. A stale plan must be discarded. Success preserves the live
   directory and replaces offsets and the journal index. Fetch a new stamp.
   Remap retained revision IDs to their depth, starting at zero. Store the
   new journal path and the remapped IDs together in application recovery.
4. Always release the plan with `db_revision_pack_free`. It closes the old
   journal on success or removes the unused candidate otherwise. Only
   retire the old file after success and after updating any durable references.

Live compaction needs temporary space for the retained journal, a second
index, relocation metadata and the largest retained frame. It cannot
bound an indefinitely growing linear undo chain. The operation does not
change the original baseline or rewrite geometry.

## Offline maintenance

Use fresh destination paths. Close and reopen the new generation before
retiring the old one. These operations leave the source untouched. They
do not switch a live session. Discard unfinished destinations after a crash.

- `db_revision_compact` writes a journal for the same baseline. It retains
  the current head and its ancestors, renumbers them in order, and omits
  abandoned branches, redo descendants and head-move frames. Keep the old
  journal if those revisions or their IDs matter. A long linear history of
  edits can still be large.
- `db_revision_checkpoint` streams a new ordinary DB5 and writes its paired
  journal header. This starts at revision zero and bounds replay work after
  switching. Budget enough disk for another full database.
- `db_revision_recover` requires an offline source. It checks the baseline,
  validates complete frames and writes the readable prefix to a new file.
  Inspect the reported omitted byte count. Incomplete prefixes and frames
  whose declared size exceeds the remaining bytes are treated as torn tails.
  A damaged length field can look like truncation. A complete frame with
  invalid contents or checksum stops recovery. Keep the original for review.
- Use `db_revision_salvage` only when explicitly accepting loss. It also
  stops before a checksum-damaged frame and discards the entire suffix,
  including any later valid commits or checkouts. It reports the skipped
  bytes and never overwrites an existing destination. A baseline mismatch
  or invalid decoded transaction is still an error.

Append synchronizes the frame before publishing the in-memory change.
A failed append truncates and synchronizes the prior length. If rollback
fails, stop editing and inspect the offline journal. A complete frame can
survive a crash before the caller receives a success result. Check the
reopened head before retrying an edit. New journal and export files also
sync their parent directory on POSIX. These guarantees depend on the
filesystem and storage device honoring flushes.

## Reproducing the comparison

Run `rt_db_revision_test --benchmark pinewood.g faa/Generic_Twin.g` from
the sample database directory. The executable also generates 8,192 extra
sphere/combination pairs and 256 one-MiB binary objects in a temporary DB5.
Each backend moves the same lexicographically first ellipsoid by 1 mm per
cycle, undoes it and redoes it. Disk uses a private copy and inverse
receipts. Revisions use a private journal and checkout. The test checks
record bytes after undo and redo, reopens the journal, exports it and
compares every exported record through ordinary librt.

One Windows x64 MSVC Release run, in milliseconds. Commit includes batch
begin, staging and publication. Timings are medians of seven cycles after
one warmup. Logical bytes count the three replacement file lengths or the
journal growth per cycle, excluding setup and export. Physical device I/O,
application staging and rendering are outside this measurement.

| Model (records) | Backend | Commit | Undo | Redo | Logical bytes/cycle |
| --- | --- | ---: | ---: | ---: | ---: |
| pinewood (184) | Disk | 14.623 | 14.024 | 13.130 | 10,511,760 |
|  | Revision | 0.781 | 0.783 | 0.796 | 261 |
| Generic Twin (4,824) | Disk | 91.149 | 89.942 | 92.008 | 13,099,032 |
|  | Revision | 0.781 | 0.712 | 0.750 | 241 |
| Synthetic (16,643) | Disk | 684.891 | 688.896 | 713.436 | 809,263,656 |
|  | Revision | 0.757 | 0.741 | 0.721 | 239 |

Single samples in milliseconds, sensitive to filesystem cache and run
order. Disk setup includes copying the source and runs first. Revision
setup includes fingerprinting. Export time excludes verification.

| Model (source bytes) | Disk setup | Revision setup | Reopen revision | Export |
| --- | ---: | ---: | ---: | ---: |
| pinewood (4,246,568) | 23.250 | 8.095 | 8.714 | 9.910 |
| Generic Twin (4,366,360) | 71.987 | 103.394 | 102.234 | 61.101 |
| Synthetic (269,754,552) | 423.707 | 521.044 | 491.447 | 651.130 |

The synthetic case favors small edits with large unchanged binary payloads.
Editing a large binary object would append its entire replacement record.

## Maintenance measurements

Single samples after eight edits and sixteen head moves. Compaction removes
the sixteen 32-byte moves, retaining the eight edits. Checkpoint time
includes writing and fingerprinting a complete baseline. The test reopens
both outputs and verifies the edited record and head separately from timing.

| Model | Compact (ms) | Checkpoint (ms) | Journal bytes before | After compaction |
| --- | ---: | ---: | ---: | ---: |
| pinewood | 4.122 | 27.168 | 2,112 | 1,600 |
| Generic Twin | 1.177 | 72.895 | 1,952 | 1,440 |
| Synthetic | 12.028 | 735.769 | 1,936 | 1,424 |

A separate check changes sixteen one-MiB binary objects in the synthetic
database. After each commit and again after reopening, the test verifies
journal-backed reads and checks that no changed directory entry owns its
payload. This measures directory retention, not total process memory.

## Large record streaming

Run `rt_db_revision_test --generate-large NEW.g` in a scratch directory.
The generator leaves a reusable DB5 with 8192 spheres, 8192 combinations
and 640 one-MiB binary attachments in addition to the seed records.
It exercises journal edits to sixteen attachments, including differences
at the end of the payload, then checks an independent exported view.
Allow space for the generated database, its export and journal.

`db5_open_stream` opens a private read-only directory for immutable DB5 input.
Close it with `db_close`. Ordinary database open behavior is unchanged.
`db5_records_equal` compares exact serialized records (including timestamps)
using two 64 KiB buffers. Revision export uses one 64 KiB transfer buffer.
Directory construction still needs per-object metadata and can read a
whole individual record. Editing an attachment still stages its replacement.

## Live journal recovery

Call `db_revision_mirror` with a fresh path before accepting edits. Keep a
durable copy of the immutable baseline alongside it. This opt-in writer
copies the existing log once, then synchronizes both logs for each edit
and checkout. After a crash, recover into a new file with
`db_revision_recover` and inspect the omitted byte count. A complete
unacknowledged frame may be visible. Both journals must be offline.
Detach with a null path, or close the view. Reinstall after successful
pack installation before resuming editing since pack renumbers IDs.
The caller owns retention of detached files.
