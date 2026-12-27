# Cleanup of Outdated Files v1

Tiles, blobs, WAL segments, vectors, summaries and catalog pages are immutable. A commit writes new
ones and leaves the former ones in place, since another process may have opened the store just before
and still read them. This is how they are removed.

## 1. What is needed

An object is needed if one of these refers to it:

- the latest manifest, directly or by its catalog pages; kept callsets are in these pages, so their
  packs are needed as long as they are not erased;
- the WAL: acknowledged segments that no manifest references yet;
- the state of the engine that cleans up, committed or not.

Packs are compared with one page of the catalog after the other, so that memory does not hold all of
their descriptors. An erasure reads all of these pages too (about 5 MB for a million people): only so
it surely finds an abandoned upload with the identifier of a pack whose object was lost.

The pending record (`warptile_meta/pending_erasure.bin`) names callsets, not objects. The command that
finds it finishes its change first and cleans up afterwards.

## 2. When other objects are deleted

A command that reads a local store holds a shared lock on `warptile_meta/.readers.lock` from before it
reads the manifest until it ends. A command that changed the store holds the write lock and tests
whether it could lock that file exclusively.

- It could: no other process has an older state open, and one that starts later reads the latest
  manifest. Everything that is not needed is deleted at once.
- It could not, or the store is remote, or `--local-state-dir` names another directory: an object is
  deleted only if it is older than 24 hours (`EngineConfig::gc_grace`), which spares the uploads of
  another writer, and if no manifest needs it that was the latest one within the last 24 hours. The
  time at which a manifest was replaced is the creation time of the next one.

`ingest`, `replace`, `delete`, `annotate` and the options of `callsets` that change something delete
only what their own commits replaced, and only in the first case, without listing the store. `compact`
and `cleanup` list the whole store and delete in both cases. Releases without the lock file are not
noticed as readers. A reader whose object is missing fails and says that the store may have been
changed or cleaned up; it never leaves the object out.

Nothing refers to a deleted object, so the order does not matter and an interrupted cleanup can be
repeated. A catalog page of an outdated manifest may be deleted at any time. A commit that needs the
same page again therefore writes it under another key, `{sha256}-{uid}.kvp`.

## 3. Manifest snapshots

The existence of snapshot `N + 1` fences off the writer of snapshot `N`
(`.planning/ADR-0002-single-writer-fencing.md`), so the object of a snapshot is never deleted. The
value of an outdated one is overwritten in place, by one atomic write, with

`WMNR\x01\x00\x00\x00 | seq: u64 LE`

Nobody can open that snapshot any more. Older releases find that its number is taken, as before.
