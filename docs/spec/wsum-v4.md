# Window Count Summaries (`.wsum`), Version 4

Part of the [catalog manifest & window summaries format](catalog-manifest-v1.md), which describes versions 1 to 3.

`data/summaries/c{contig:05}_w{window_idx:010}/{uid}.wsum` stores what the region summary query returned
for one compacted window, for the subjects registered at that time. A summary only saves time: a reader
that cannot use it evaluates the genotypes. Releases before version 4 do that with every summary of
version 4, and report it as damaged.

## 1. Layout

`magic (8 B) = WSUM\x04\x00\x00\x00 | body_len: u64 | body | body_crc32: u32`, where `body` is
`raw_len: u64 | Zstd frame` of

```text
window_inputs: [u8; 32] | alleles: [u8; 32] | listed: [u8; 32] | modalities: u8
varint n x (stripe: u32 | inputs: [u8; 32] | mask)            stripes with a tile, ascending
varint d x (10 x varint count | hwe_mid_p: f64 bits)          distinct counts
varint a x varint index into the d counts                     one per allele
a x mark: [u8; 3]                                             first bytes of its vrs_digest
track
```

- `alleles` is the SHA-256 of the `AlleleUid`s of the rows, ordered by position, then identifier.
  `listed` is that of the alleles that had to have a row even if nobody carries them.
- `mask` holds the subjects registered in the stripe: `varint r x (varint gap | varint length)`. A run
  starts `gap` after the end of the previous one, the first one after 0.
- The marks find the rows of a summary in a longer list of alleles. A new allele can have the mark of
  an old one, so the result counts only if the alleles found have the digest `alleles`.

## 2. Track

An allele without a row is carried by none of the subjects. Its counts depend on the position alone:

`varint s | s x varint (2 x distance + is_some) | 4 x (varint per step with is_some = 1)`

Each step is valid from its position to the next one. `distance` is that from the previous step, for the
first one from 0. Steps with `is_some = 0` have nobody callable, as has everything before the first
step. The four columns are written one after another as zigzag differences from the previous value:

1. `callable` subjects,
2. `2 x callable - AN`, with `AN` including `*`,
3. copies of `*`,
4. `callable` minus the subjects eligible for Hardy-Weinberg statistics.

There are at most 65,536 steps, however many subjects a store has.

## 3. When a Summary Applies

- `window_inputs` is a SHA-256 over the evaluation version, window, query policy, contig kind, `PAR`,
  and the assay scope and site QC of `modalities` in precedence order.
- `inputs` is a SHA-256 over the stripe, its tile object key, the WAL records of the window, the active
  subjects of each modality and, on sex chromosomes, the karyotypes. Subjects that are not in `mask`
  are left out.

All digests must be equal to those of the store, and every stripe with a tile in the window must be listed.
Subjects outside `mask` then have uncompacted data at most, which the reader counts and adds.

## 4. Adding an Import

Counts and tracks of different subjects add up. After an import that added subjects to tiles, the writer
reads the previous summary, counts only the new subjects in the new tiles, and adds. It evaluates the
window again unless all of this holds:

- Every changed tile was made by adding planes of new subjects to the previous tile, or is the first one of
  its stripe, and is still the current one. The stripe has no WAL records in the window.
- All digests are equal to those of the store if the previous tile keys are put in place of the new ones.
- None of the new subjects is in a `mask`.
- All rows of the previous summary are found among the alleles of the new one.

Stripes without a changed tile keep `inputs` and `mask`.

## 5. Subtracting Deactivated Callsets

A deleted callset stays in the tiles, and only the vector of its stripe tells that it does not count. The writer that
deactivated callsets keeps the vectors from before. It counts the people whose active callsets changed twice, with
the vectors from before and with those of now, and changes the counts and the track by the difference. This is exact, as
the counts of different people add up. It evaluates the window again unless all of this holds:

- All digests are equal to those of the store with the vectors from before.
- All rows are found again. The listed alleles are the same, unless there are subjects outside `mask`.
- The WAL records of the window in the stripes of these people are of subjects outside `mask`. Their alleles may lack a row.
