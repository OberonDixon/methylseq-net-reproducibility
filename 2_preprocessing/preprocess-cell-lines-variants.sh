#!/bin/bash
#SBATCH --job-name=preprocess-cell-lines-variants
#SBATCH --account=fc_nilah
#SBATCH --partition=savio3
#SBATCH --qos=savio_normal
#SBATCH --nodes=1
#SBATCH --time=8:00:00
#SBATCH --output=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_methylseqnet_variants_%A_%a.out
#SBATCH --error=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_methylseqnet_variants_%A_%a.err
#SBATCH --array=0-8 # one task per cell line, in the order of CELL_LINES below

# One dataset per cell line, so that each has the sequence of its own two haplotypes (phases 0 and 1). Only the regions of fold3 are preprocessed:
# the variant sequence is for inference only. Datasets are written to <root>/<cell line>/. The reference-sequence counterpart of each is the same
# regions of the existing long_read_cell_lines_phased_masked_5prime dataset.
module load anaconda3
source "$(conda info --base)/etc/profile.d/conda.sh"
source activate methylseqnet-reproducibility

# The cell lines with a vcf_file in long_read_cell_lines_phased.tsv; not GM12878 (no VCF matches the orientation of its bigwigs) or Hap1 (haploid).
CELL_LINES=("HepG2" "Panc1" "Caco-2" "THP-1" "Jurkat" "Hek293" "K562" "H1" "H9")
DATASET_SPLIT="fold3"
OUTPUT_ROOT=/global/scratch/projects/vector_streetslab/oberon/methylseqnet_manuscript_datasets/long_read_cell_lines_phased_masked_5prime_variants

CELL_LINE=${CELL_LINES[$SLURM_ARRAY_TASK_ID]}
CONFIG_DIR=$(methylseqnet-repro-path configs)

methylseqnet-preprocess \
    --config "$CONFIG_DIR/preprocess/preprocess_borzoi_long_read_cell_lines_phased_masked_variants.gin" \
    --subset "$DATASET_SPLIT" \
    --gin-param "PhasedFiberRNA.state_names=['${CELL_LINE}']" \
    --gin-param "PreprocessingPipeline.output_directory='${OUTPUT_ROOT}/${CELL_LINE}/'"
