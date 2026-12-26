# Phase sets in capsules

A phase set names the genotypes of a person that are phased with each other. Lossless capsules keep `PS`,
`PSL`, `PSO` and all other fields as they are. This file defines what quantized capsules (`biobank-dual`)
keep. Profiles without capsules keep only which copy has an allele ([phase](wtl-phase-v1.md)).

## What is kept

For a phased call (`|`), the first that there is of `PS`, `PSL` with `PSO`, and `PID` of GATK. For a call
`0/1` or `1/0` that is not phased, `PID` with `PGT`, if `PGT` is `0|1` or `1|0`. Not kept are:

- `PS` of other genotypes that are not phased, where it has no meaning;
- `PID` of homozygous calls, and `PID` beside `PS`, with which GATK says the same twice;
- `PGT` of phased calls, where it repeats the genotype;
- names of more than 255 bytes and lists of more than 8 entries.

## Mark

The byte `mode` of the metadata section is `2` instead of `1` if the header of the source file declares `PS`,
`PSL` or `PID`. Then a call without a phase set had none in the file. With `1`, the file declares none or
the capsule is from a release that dropped them, and only the header, which the store keeps, tells which.
Older releases refuse `2` as an invalid mode. Capsules of files without phase sets are the same bytes as
before.

## Lane

It ends the quantized record lanes if `qflags` has `0x20`. Neighbouring calls mostly have the same phase set,
so runs of calls are stored. There are two lists of runs: one over the calls that are phased (bit `0x10` of
the genotype byte), and one over those that are not and are `0/1` or `1/0` with `REF` on the other copy (`gt_code` 1 or 3, without
bit `0x40`). Each list is two byte strings, both with a varint length: the heads and the values.

A head is a varint `calls << 3 | kind`. The first call of a run is the next of the list. Calls after the
last run have no phase set. The kinds, with their values:

| Kind | Phase set | Value |
|---|---|---|
| `0` | none | nothing |
| `1` | `PS` that is a number | zz difference to the position of the first call of the run |
| `2` | `PS` that is a text | string |
| `3` | `PSL` and `PSO` | both as a varint count and varints |
| `4` | `PID` that starts with a position, as `1234_A_G` | zz difference to the position of the first call, and the rest as a string |
| `5` | any other `PID` | string |

Positions are those of the position lane, 0-based. In the second list, a value is followed by one bit per
call of the run, the lowest first, in whole bytes: `1` if `PGT` is `1|0`.

## Size

200 people with 12,253 sites in 524 kb of chromosome 22, of whom 97 % of the heterozygous calls are phased:

| Phase sets | Bytes of the capsules | Added |
|---|---|---|
| none | 2,428,016 | |
| mean length 300 kb, as from long reads | 2,439,196 | 0.5 % |
| mean length 300 bases, as from short reads | 2,485,842 | 2.4 % |
