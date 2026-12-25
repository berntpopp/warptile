# Coverage layer (`.wcov`), version 1

Coverage is optional. It says where the sequencing depth of a sample reaches given levels, and is kept
beside the genotypes in `warptile_meta/coverage/<number>.wcov`. No genotype refers to it, and only
`--min-depth` and `sex-check` use it. The files name their samples by subject identifier and are not encrypted.

A **track** is the coverage of one input file and belongs to one or more subjects: samples that were
sequenced with one capture kit can share the track of its target regions. A subject has one track. If
several files name it, which happens only when a writer was interrupted, the highest number counts.

## File

The parts are those of the [annotation layer](wann-layer-v1.md), with the magic `WCOV\x01\0\0\0` for the
file and `WCVB\x01\0\0\0` for the blocks. The count in the directory is the number of tracks in the block.
A file holds up to 64 tracks. Windows in which no track reaches the lowest level are left out.

## Header

JSON:

| Key | Content |
|---|---|
| `warptile` | version of the writer |
| `levels` | depths, ascending, at most 15 |
| `tracks` | list of tracks |

and per track:

| Key | Content |
|---|---|
| `file`, `sha256` | name and SHA-256 of the input file |
| `targets` | whether the file listed target regions; these reach every level |
| `bases` | number of bases with at least the depth of each level |
| `depths` | optional: for `autosomes`, `x` and `y` outside the pseudoautosomal regions, the number of `bases` with reads and the sum of their `depths`; `limits` is `true` if these are the lower limits of classes. Absent for target regions and files of older releases |
| `subjects` | subject identifiers |

## Block

For each track with data in the window, ascending, all numbers as `varint`:

1. index of the track in the header,
2. number of changes,
3. per change `distance * 16 + reached`: the distance to the previous change (the first one: to the start
   of the window), and how many levels are reached from there on.

Each window starts with no level reached.

## Reading a genotype

With `--min-depth N`, a genotype of a subject at a position (that of the first base of `REF`) counts as
missing if its track does not reach `N` there. This holds for carriers, reference genotypes and gVCF
blocks alike, and never turns a missing genotype into a reference genotype. A subject without a track is
missing everywhere. A subject without a copy of the locus, such as a woman on `chrY`, stays absent.

## Erasure

Erasing a subject, or deleting its last callset, takes it out of all tracks. A track without subjects is
removed with its data and the name of its input file.
