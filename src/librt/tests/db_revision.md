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
ordinary handles. Other GED commands have not been converted.

## Storage limits

A single writer appends checksummed frames containing a parent and changed
DB5 records. A deletion stores a tombstone. A checkout appends a 32-byte
head move. Publication follows successful journal sync. A failed append
attempts to truncate to the previous boundary. A damaged tail requires
recovery and is never automatically discarded.

Use trusted local files. Opening scans the baseline and journal. The
directory, history index, and materialized changed records consume memory.
Checkout may walk ancestors and publication still rebuilds reference
counts. There is no history compaction, automatic recovery, concurrent
editing, or support for editing global metadata. The journal format is
experimental.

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
| pinewood (184) | Disk | 13.490 | 14.379 | 14.410 | 10,511,760 |
| | Revision | 2.592 | 2.542 | 2.428 | 261 |
| Generic Twin (4,824) | Disk | 97.784 | 109.049 | 107.352 | 13,099,032 |
| | Revision | 49.435 | 49.803 | 48.601 | 241 |
| Synthetic (16,643) | Disk | 901.857 | 847.917 | 849.009 | 809,263,656 |
| | Revision | 95.600 | 95.349 | 100.865 | 239 |

Single samples in milliseconds, sensitive to filesystem cache and run
order. Disk setup includes copying the source and runs first. Revision
setup includes fingerprinting. Export time excludes verification.

| Model (source bytes) | Disk setup | Revision setup | Reopen revision | Export |
| --- | ---: | ---: | ---: | ---: |
| pinewood (4,246,568) | 18.317 | 8.427 | 10.733 | 9.873 |
| Generic Twin (4,366,360) | 84.307 | 83.617 | 117.010 | 65.305 |
| Synthetic (269,754,552) | 568.173 | 435.805 | 552.916 | 833.347 |

The synthetic case favors small edits with large unchanged binary payloads.
Editing a large binary object would append its entire replacement record.
