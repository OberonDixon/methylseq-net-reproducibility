#!/bin/bash
#SBATCH --job-name=preprocess-short-read-cell-lines
#SBATCH --account=fc_nilah
#SBATCH --partition=savio3
#SBATCH --qos=savio_normal
#SBATCH --nodes=1
#SBATCH --time=16:00:00
#SBATCH --output=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_shortreadcelllines_%A_%a.out
#SBATCH --error=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_shortreadcelllines_%A_%a.err
#SBATCH --array=8 # one task per entry of DATASET_SPLITS (0-7 the folds, 8 fold4+basenji2-holdout)

# Preprocess the short-read cell line dataset (bisulfite + ATAC + CAGE for 8 cell lines), one fold per array task so that the folds
# run in parallel on different nodes.
source activate methylseqnet-reproducibility

DATASET_SPLITS=(
    "fold0"
    "fold1"
    "fold2"
    "fold3"
    "fold4"
    "fold5"
    "fold6"
    "fold7"
    "fold4+basenji2-holdout"
)

CONFIG_DIR=$(methylseqnet-repro-path configs)
CONFIG_FILE="$CONFIG_DIR/preprocess/preprocess_borzoi_short_read_cell_lines.gin"

# Get the fold for this array task
DATASET_SPLIT=${DATASET_SPLITS[$SLURM_ARRAY_TASK_ID]}

methylseqnet-preprocess --config $CONFIG_FILE --subset $DATASET_SPLIT
