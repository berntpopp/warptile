#!/usr/bin/env bash
# Builds the reference file of `warptile ancestry` from the 1000 Genomes Project (GRCh38).
#
#   scripts/ancestry/build_reference.sh OUT.tsv [WORKDIR]
#
# Needs curl, bcftools, awk and warptile (or WARPTILE=path). It streams about 25 GB and keeps about 3 GB in
# WORKDIR, which can be deleted afterwards. A second run goes on where the first one stopped. JOBS=N
# chromosomes are read at the same time (4). Only public data are used, see docs/spec/ancestry.md for
# their sources, terms and what to cite.
set -euo pipefail

OUT=$(realpath -m "${1:?usage: build_reference.sh OUT.tsv [WORKDIR]}")
WORK=$(realpath -m "${2:-ancestry-build}")
WARPTILE=${WARPTILE:-warptile}
JOBS=${JOBS:-4}
COMPONENTS=${COMPONENTS:-20}
export TGP=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage
BROAD=https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database
mkdir -p "$WORK"
cd "$WORK"

fetch() {
    [ -s "$2" ] && return
    curl -sS --fail --retry 5 -o "$2.part" "$1"
    mv "$2.part" "$2"
}

# 1. Positions that data of any kind are likely to have: coding exons, and SNVs on the arrays of both
# HapMap 3 and Omni 2.5.
fetch "$BROAD/1000G_omni2.5.hg38.vcf.gz" omni.vcf.gz
fetch "$BROAD/hapmap_3.3.hg38.vcf.gz" hapmap.vcf.gz
fetch "$UCSC/ccdsGene.txt.gz" ccds.txt.gz
if [ ! -s candidates.bed ]; then
    for list in omni hapmap; do
        bcftools query -i 'TYPE="snp"' -f '%CHROM\t%POS0\t%POS\n' $list.vcf.gz |
            grep -E '^chr[0-9]+[[:space:]]' | LC_ALL=C sort -u > $list.bed
    done
    LC_ALL=C comm -12 omni.bed hapmap.bed > array.bed
    gzip -dc ccds.txt.gz | awk 'BEGIN { OFS = "\t" } $3 ~ /^chr[0-9]+$/ {
        n = split($10, from, ","); split($11, to, ",")
        for (i = 1; i < n; i++) print $3, from[i], to[i] }' |
        sort -k1,1 -k2,2n | awk 'BEGIN { OFS = "\t" }
        $1 == c && $2 <= e { if ($3 > e) e = $3; next }
        { if (c != "") print c, s, e; c = $1; s = $2; e = $3 }
        END { print c, s, e }' > coding.bed
    # Without regions where alleles stay together over long distances (Price et al. 2008, lifted to GRCh38,
    # with the inversion on chr17), which would get components of their own.
    cat > long.bed <<'REGIONS'
chr1	47534328	51534328
chr2	85919365	100517106
chr2	134242429	139242430
chr2	182017442	189017441
chr3	47458510	49962567
chr3	83450849	86950850
chr3	88917310	96017311
chr5	44464140	51168409
chr5	98636299	101136300
chr5	129636407	132636408
chr5	136164310	139164310
chr6	24999772	33532223
chr6	56999992	63934285
chr6	139637169	142137170
chr7	55157791	66867779
chr8	7105079	13105082
chr8	42942071	49001173
chr8	110918593	113918595
chr10	36671065	43184546
chr11	46021868	57475951
chr11	87127357	90766832
chr12	32955798	41319931
chr12	110599599	113099650
chr17	42763000	47087000
chr20	33412194	35912078
REGIONS
    cat array.bed coding.bed | sort -k1,1 -k2,2n > both.bed
    awk 'BEGIN { OFS = "\t" } NR == FNR { from[$1, ++n[$1]] = $2; to[$1, n[$1]] = $3; next }
        { for (i = 1; i <= n[$1]; i++) if ($3 > from[$1, i] && $2 < to[$1, i]) next; print }' \
        long.bed both.bed > candidates.bed.part
    mv candidates.bed.part candidates.bed
fi

# 2. The 2,504 unrelated people of phase 3 at common SNVs with two alleles. Without A/T and C/G, whose
# strand cannot be told, as data of arrays may have either.
fetch "$TGP/1000G_2504_high_coverage.sequence.index" people.index
fetch "$TGP/20130606_g1k_3202_samples_ped_population.txt" population.txt
grep -v '^##' people.index | cut -f 10 | grep -E '^(HG|NA)[0-9]+$' | sort -u > people.txt
chromosome() {
    [ -s "sites.$1.bcf" ] && return
    awk -v c="chr$1" '$1 == c' candidates.bed > "candidates.$1.bed"
    local try
    for try in 1 2 3 4 5; do
        if curl -sS --fail --speed-limit 200000 --speed-time 60 \
            "$TGP/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr$1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz" |
            bcftools view -T "candidates.$1.bed" -S people.txt -m2 -M2 -v snps -Ou - |
            bcftools view -q 0.05:minor -e '(REF="A" && ALT="T") || (REF="T" && ALT="A") || (REF="C" && ALT="G") || (REF="G" && ALT="C")' -Ou - |
            bcftools annotate -x INFO,ID,QUAL,^FORMAT/GT -Ob -o "sites.$1.part" -; then
            mv "sites.$1.part" "sites.$1.bcf"
            echo "chr$1: $(bcftools view -H -G "sites.$1.bcf" | wc -l) sites" >&2
            return
        fi
        echo "chr$1: attempt $try failed" >&2
        sleep 20
    done
    return 1
}
export -f chromosome
export SHELLOPTS
seq 22 | xargs -P "$JOBS" -I {} bash -c 'chromosome {}'

# 3. Nearly independent sites: first among the coding ones, which are few, then among the others that are at
# least 50 kb away from them.
rm -rf store
"$WARPTILE" init --store store --plaintext --profile locus-gt > /dev/null
bcftools concat -Ob -o all.bcf $(for c in $(seq 22); do echo "sites.$c.bcf"; done)
"$WARPTILE" ingest --store store --plaintext --bulk-load --input all.bcf --coord-system GRCh38 > /dev/null
"$WARPTILE" relatedness --store store --plaintext --out related.tsv --unrelated unrelated.txt > /dev/null

prune() { "$WARPTILE" ld --store store --plaintext --keep people.keep --min-maf 0.05 --min-call-rate 0.99 \
    --indep-pairwise 1000kb 1 0.1 "$@" > /dev/null; }

# Reference groups. ACB and ASW have ancestry of several of the groups, so they cannot stand for one.
awk 'BEGIN { OFS = "\t"; print "sample", "ancestry", "population" }
    NR == FNR { used[$1]; next }
    ($2 in used) && $6 != "ACB" && $6 != "ASW" { print $2, $7, $6 }' unrelated.txt population.txt > labels.tsv
awk 'NR == FNR { if (FNR > 1) known[$1]; next } $1 in known { print $1 }' labels.tsv unrelated.txt > people.keep

"$WARPTILE" regions --store store --plaintext --add coding=coding.bed > /dev/null
prune --where 'in_bed(coding)' --out kept.coding.tsv
awk 'BEGIN { OFS = "\t" } /^chr/ { from = $2 - 50000; print $1, (from < 0 ? 0 : from), $2 + 50000 }' \
    kept.coding.tsv > near.bed
"$WARPTILE" regions --store store --plaintext --add near=near.bed > /dev/null
prune --where 'not in_bed(near)' --out kept.other.tsv
{
    echo "##alleles-chosen-by=coding alleles, then array alleles 50 kb away from them, each with" \
        "$(sed -n 's/^##alleles-chosen-by=//p' kept.coding.tsv)"
    grep -v '^##' kept.coding.tsv
    grep '^chr' kept.other.tsv
} > kept.tsv
echo "$(grep -c '^chr' kept.coding.tsv) coding and $(grep -c '^chr' kept.other.tsv) other sites" >&2

# 4. Components, and the places of the reference people among them.
"$WARPTILE" pca --store store --plaintext --keep people.keep --alleles kept.tsv --components "$COMPONENTS" \
    --keep-genotypes 2000 --labels labels.tsv --loadings "$OUT" --out pcs.tsv > pca.json
ls -l "$OUT" >&2
