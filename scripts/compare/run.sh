#!/usr/bin/env bash
# Warptile and PLINK 2 on one simulated cohort: import and association tests.
# usage: run.sh WARPTILE HAPLOTYPES PEOPLE NEW_SITES WORK_DIR [THREADS]
# HAPLOTYPES: phased genotypes of real people, see README.md. PLINK2 names another binary.
set -euo pipefail
warptile=$(realpath "$1") haplotypes=$(realpath "$2") people=$3 sites=$4 work=$5 threads=${6:-$(nproc)}
here=$(cd "$(dirname "$0")" && pwd)
plink2=${PLINK2:-plink2}
export RAYON_NUM_THREADS=$threads
mkdir -p "$work" && cd "$work"
: > times.tsv
timed() { # NAME COMMAND...
    local name=$1; shift
    /usr/bin/time -a -o times.tsv -f "$name\t%e\t%U\t%S\t%M" "$@" > "$name.log" 2>&1 \
        || { echo "$name failed, see $work/$name.log" >&2; exit 1; }
}
[ -x cohort ] || cc -O2 -o cohort "$here/cohort.c" -lm
[ -s cohort.bcf ] || { ./cohort "$people" 1 "$sites" $((sites / 2)) 200000 gt 0 "$people" 0 0 < "$haplotypes" \
    | bcftools view --threads "$threads" -Ob -o part.bcf && mv part.bcf cohort.bcf; }
[ -s p.cov ] || python3 "$here/phenotypes.py" "$people" p

rm -rf store out.* px.*
"$warptile" init --store store --plaintext --profile locus-gt > /dev/null
timed import-warptile "$warptile" ingest --store store --plaintext --input cohort.bcf \
    --modality srs-wgs --bulk-load
timed import-plink2 "$plink2" --threads "$threads" --bcf cohort.bcf --make-pgen --out px
timed q1-warptile "$warptile" gwas --store store --plaintext --phenotypes p.q1 --covariates p.cov --out out.q1
timed q1-plink2 "$plink2" --threads "$threads" --pfile px --pheno p.q1 --covar p.cov \
    --covar-variance-standardize --glm hide-covar --out px.one
timed cc-warptile "$warptile" gwas --store store --plaintext --phenotypes p.cc --case-control \
    --covariates p.cov --out out.cc
timed q10-warptile "$warptile" gwas --store store --plaintext --phenotypes p.q10 --covariates p.cov --out out.q10
timed q10-plink2 "$plink2" --threads "$threads" --pfile px --pheno p.q10 --covar p.cov \
    --covar-variance-standardize --glm hide-covar --out px.ten
(printf 'step\twall_s\tuser_s\tsystem_s\tpeak_KiB\n'; cat times.tsv) | column -t
du -sh store; du -ch px.pgen px.pvar px.psam | tail -1
python3 "$here/compare_plink.py" out.q1 px.one.q0.glm.linear
