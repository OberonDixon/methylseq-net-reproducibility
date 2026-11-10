#!/usr/bin/env bash
set -euo pipefail

# Windows of one Borzoi fold that do not overlap ANY window of the original Basenji2 training split, as a regions bed whose
# subset name (column 4) is <fold>-not-train, e.g. fold4-not-train, so that methylseqnet preprocessing can use it with
# `--subset fold4-not-train` (set regions_bed to the output bed). Evaluating Borzoi, AlphaGenome and Basenji2 models on these
# windows is free of training-set leakage for all three: AlphaGenome rep1 tests on Borzoi fold4 (the default here), Borzoi never
# trains on its validation/test folds, and the Basenji2 weights have never seen the windows that remain after removing everything
# that overlaps basenji2 "train" (80.6% of fold4 overlaps it). Note that chrX is absent from basenji2 train, so chrX windows are
# always kept. The windows are not spread evenly over the genome (on fold4, 67% of the unique sequence is one block on chr2);
# filter the prediction outputs by chromosome to look at subsets.
#
# Outputs, in OUT_DIR:
#   <fold>-not-train.bed                 chrom, start, end, <fold>-not-train
#   <fold>-not-train.summary.txt         window counts, unique Mb and per-chromosome counts
#
# Environment (all optional):
#   FOLD        Borzoi fold to filter, default fold4
#   OUT_DIR     default <repo>/reference/holdout-intersection
#   BORZOI_BED, BASENJI2_BED   the split beds, default the ones in <repo>/reference
#   BEDTOOLS    the bedtools to use (default: bedtools; needs the methylseqnet-reproducibility environment or a bedtools module)
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
FOLD="${FOLD:-fold4}"
BORZOI_BED="${BORZOI_BED:-${REPO_DIR}/reference/borzoi-human-splits/sequences_human.bed}"
BASENJI2_BED="${BASENJI2_BED:-${REPO_DIR}/reference/basenji2-human-splits/sequences.bed}"
OUT_DIR="${OUT_DIR:-${REPO_DIR}/reference/holdout-intersection}"
BEDTOOLS="${BEDTOOLS:-bedtools}"
SUBSET="${FOLD}-not-train"

command -v "$BEDTOOLS" >/dev/null || {
    echo "Error: ${BEDTOOLS} not found; activate the methylseqnet-reproducibility environment (bioconda::bedtools) or set BEDTOOLS" >&2
    exit 1
}
for f in "$BORZOI_BED" "$BASENJI2_BED"; do
    [ -s "$f" ] || { echo "Error: missing or empty split bed: $f" >&2; exit 1; }
done

mkdir -p "$OUT_DIR"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
OUT_BED="${OUT_DIR}/${SUBSET}.bed"
SUMMARY="${OUT_DIR}/${SUBSET}.summary.txt"

# the fold's windows, and the basenji2 training windows (split name in column 4 of both beds)
awk -v f="$FOLD" 'BEGIN{OFS="\t"} $4==f {print $1,$2,$3}' "$BORZOI_BED" | sort -k1,1 -k2,2n > "$TMP/fold.bed"
awk 'BEGIN{OFS="\t"} $4=="train" {print $1,$2,$3}' "$BASENJI2_BED" | sort -k1,1 -k2,2n > "$TMP/b2train.bed"
[ -s "$TMP/fold.bed" ] || { echo "Error: no windows of ${FOLD} in ${BORZOI_BED}" >&2; exit 1; }

# -v keeps the windows with no overlap (not even 1 bp) with any training window
"$BEDTOOLS" intersect -v -a "$TMP/fold.bed" -b "$TMP/b2train.bed" | awk -v s="$SUBSET" 'BEGIN{OFS="\t"} {print $1,$2,$3,s}' > "$OUT_BED"

{
    N_ALL=$(wc -l < "$TMP/fold.bed")
    N_KEPT=$(wc -l < "$OUT_BED")
    MB_ALL=$("$BEDTOOLS" merge -i "$TMP/fold.bed" | awk '{s+=$3-$2} END{printf "%.1f", s/1e6}')
    MB_KEPT=$("$BEDTOOLS" merge -i "$OUT_BED" | awk '{s+=$3-$2} END{printf "%.1f", s/1e6}')
    echo "${FOLD}: ${N_ALL} windows, ${MB_ALL} Mb unique"
    echo "${SUBSET}: ${N_KEPT} windows ($(awk -v a="$N_KEPT" -v b="$N_ALL" 'BEGIN{printf "%.1f", 100*a/b}')%), ${MB_KEPT} Mb unique"
    echo "windows per chromosome:"
    cut -f1 "$OUT_BED" | sort | uniq -c | sort -k1,1nr | awk '{printf "  %s\t%s\n", $2, $1}'
} > "$SUMMARY"

cat "$SUMMARY"
echo "Wrote ${OUT_BED}"
