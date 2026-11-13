#!/usr/bin/env bash
set -euo pipefail
RNA_DIR=$(methylseqnet-repro-path rna_tracks)
HAPLOTYPES_DIR=$(methylseqnet-repro-path haplotypes)
GENOMES_DIR=$(methylseqnet-repro-path genomes)
OUT_DIR="$HAPLOTYPES_DIR"

TRIO_FASTA="$HAPLOTYPES_DIR/transloc-asm-v0.20.0-r639.trio.fa.gz"
REFERENCE="$GENOMES_DIR/hg38.fa"
SAMPLE="UDN318336"
THREADS=16
OUTPUT_STEM=${HAPLOTYPES_DIR}/${SAMPLE}.hg38
VCF_FILE=${OUTPUT_STEM}.dip.vcf.gz

echo "=== Trio Assembly to Phased VCF Pipeline (using dipcall) ==="
echo ""

# Create output directories
mkdir -p ${OUT_DIR}/haplotypes

echo "=== Step 1: Extracting haplotypes from trio assembly ==="
# Extract haplotype 1
zcat ${TRIO_FASTA} | \
awk '/^>h1/{p=1} /^>/ && !/^>h1/{p=0} p' | \
sed 's/^>h1/>/' > ${OUT_DIR}/haplotypes/hp1.fa

# Extract haplotype 2
zcat ${TRIO_FASTA} | \
awk '/^>h2/{p=1} /^>/ && !/^>h2/{p=0} p' | \
sed 's/^>h2/>/' > ${OUT_DIR}/haplotypes/hp2.fa

echo "Haplotype 1 contigs: $(grep -c '^>' ${OUT_DIR}/haplotypes/hp1.fa)"
echo "Haplotype 2 contigs: $(grep -c '^>' ${OUT_DIR}/haplotypes/hp2.fa)"

echo ""
echo "=== Step 2: Running dipcall (alignment + variant calling + phasing) ==="
echo "This may take 1-2 hours..."

# Run dipcall - does everything in one command!
run-dipcall \
    -t ${THREADS} \
    "$OUTPUT_STEM" \
    ${REFERENCE} \
    ${OUT_DIR}/haplotypes/hp1.fa \
    ${OUT_DIR}/haplotypes/hp2.fa | make -j 2 -f -

echo ""
echo "=== Pipeline Complete! ==="
echo ""
echo "Output files:"
echo "  Main VCF (all variants):     ${OUT_DIR}/${SAMPLE}.hg38.dip.vcf.gz"
echo "  Confident regions BED:       ${OUT_DIR}/${SAMPLE}.hg38.dip.bed"
echo "  PAF alignment (maternal):    ${OUT_DIR}/${SAMPLE}.hg38.hap1.paf.gz"
echo "  PAF alignment (paternal):    ${OUT_DIR}/${SAMPLE}.hg38.hap2.paf.gz"
echo "  BAM alignment (maternal):    ${OUT_DIR}/${SAMPLE}.hg38.hap1.bam"
echo "  BAM alignment (paternal):    ${OUT_DIR}/${SAMPLE}.hg38.hap2.bam"
echo ""
echo "VCF Statistics:"
bcftools stats ${OUT_DIR}/${SAMPLE}.hg38.dip.vcf.gz | grep "^SN"
echo ""
echo "Variant counts by type:"
bcftools view -H ${OUT_DIR}/${SAMPLE}.hg38.dip.vcf.gz | \
    awk '{print length($4), length($5)}' | \
    awk '{
        if ($1 == 1 && $2 == 1) snp++
        else if ($1 < $2) ins++
        else if ($1 > $2) del++
        else complex++
    }
    END {
        print "SNPs:", snp
        print "Insertions:", ins
        print "Deletions:", del
        print "Complex:", complex
    }'

tabix -f -p vcf ${VCF_FILE}

bcftools consensus -f "$GENOMES_DIR/hg38.fa" -H 1 \
    -i 'TYPE="snp"' ${VCF_FILE} \
    > "${HAPLOTYPES_DIR}/${SAMPLE}.hg38.HP1.fa"
bcftools consensus -f "$GENOMES_DIR/hg38.fa" -H 2 \
    -i 'TYPE="snp"' ${VCF_FILE} \
    > "${HAPLOTYPES_DIR}/${SAMPLE}.hg38.HP2.fa"

python generate_balanced_translocation.py
