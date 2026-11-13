#!/bin/bash
#SBATCH --job-name=preprocess-borzoi-split
#SBATCH --account=fc_nilah
#SBATCH --partition=savio3
#SBATCH --qos=savio_normal
#SBATCH --nodes=1
#SBATCH --time=16:00:00
#SBATCH --output=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_methylseqnet_%A_%a.out
#SBATCH --error=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_methylseqnet_%A_%a.err
#SBATCH --array=8 # one task per entry of DATASET_SPLITS (0-7 the folds, 8 fold4+basenji2-holdout)

# Command(s) to run:
# Run folds separately only different nodes to speed up preprocessingq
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

CONFIG_FILES=(
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_borzoi_atlas.gin"
) 
# Get the config for this array task
DATASET_SPLIT=${DATASET_SPLITS[$SLURM_ARRAY_TASK_ID]}
CONFIG_FILE=${CONFIG_FILES[$SLURM_ARRAY_TASK_ID]}

methylseqnet-preprocess --config $CONFIG_FILE --subset $DATASET_SPLIT