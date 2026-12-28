# Comparisons with other tools

Everything here uses public or simulated data. `bcftools`, `plink2`, a C compiler, GNU `time` and Python with NumPy are needed
(for example from bioconda).

## Import and association tests

The simulated people are mosaics of real haplotypes, with new rare sites, missing genotypes, some children and some twins. The
haplotypes come from the phased 1000 Genomes genotypes, for example 2 Mb of chromosome 22:

```bash
base=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
bcftools view -r chr22:20000000-22000000 -m2 -M2 -v snps,indels \
    "$base/1kGP_high_coverage_Illumina.chr22.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' > haplotypes.txt
cargo build --release --locked
bash scripts/compare/run.sh target/release/warptile haplotypes.txt 10000 5000 /scratch/compare 16
```

`run.sh` prints the wall and CPU time and the peak memory of each step, the sizes, and the largest differences between the results.
PLINK 2 also lists alleles that nobody has (`P` is `NA`).
It keeps the simulated cohort, so that another binary can be measured on it. For a cluster with SLURM, adapt and submit `slurm.sbatch`.

- Compare versions with the same threads, alternately and several times. CPU time says more than wall time on a shared machine.
- For final numbers build with `CARGO_PROFILE_RELEASE_LTO=thin`.
- `cohort.c` describes its arguments at the top. It can also write a part of the people, for imports in batches.

## Runs of homozygosity

```bash
python3 scripts/compare/roh_cohort.py write 211 4000 0.005 200 all roh.vcf truth.tsv
python3 scripts/compare/roh_cohort.py score truth.tsv runs.tsv
```

The first command simulates 200 people with 4,000 sites, 0.5 % wrong genotypes and planted runs. `carriers` in place of `all` leaves
out `0/0` genotypes. `runs.tsv` has a person, the start and the end of a run in each line, from any tool.
