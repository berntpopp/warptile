`vep-rs.vcf.gz` is the output of vep-rs 1.1.0 (Bioconda, https://github.com/natera-open-source/vep-rs,
Apache-2.0) for six records written for this test, with `--vcf --compress_output gzip` and the LOFTEE
plugin, on the transcript cache and reference of its test corpus `GRCh38-plugin-loftee-fixture`. The
path of the cache was removed from the header. The file is plain `gzip`, not `BGZF`.

`outputs.*` are the outputs of vep-rs 1.1.0 for `outputs.input.vcf` with `--vcf`, `--json` and
`--tab --uploaded_allele`, and with `--tab` alone (`outputs.named.tab.gz`); all but the last have
`--allele_number --symbol --canonical --hgvs`. `outputs.parquet` has the same with `--output_format parquet
--uploaded_allele`. The reference is a random sequence and its genes are made up.
