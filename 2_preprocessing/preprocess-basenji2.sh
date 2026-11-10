#!/bin/bash
#SBATCH --job-name=preprocess-basenji2-split
#SBATCH --account=fc_nilah
#SBATCH --partition=savio3
#SBATCH --qos=savio_normal
#SBATCH --nodes=1
#SBATCH --time=16:00:00
#SBATCH --output=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_basenji2split_%A_%a.out
#SBATCH --error=/clusterfs/nilah/oberon/lightning/sbatch_logs/preprocess_basenji2split_%A_%a.err
#SBATCH --array=0-11 # 4 datasets x 3 splits: tasks 0-2 atlas, 3-5 unphased long-read, 6-8 phased masked long-read, 9-11 short-read (each train,valid,test).

# Preprocess the four datasets on the original Basenji2 train/valid/test split (reference/basenji2-human-splits/sequences.bed, 131072 bp
# windows) instead of the Borzoi folds, for training the Basenji2-based models without overlap between their pretraining data and our
# validation/test regions. One (dataset, split) per array task so that they run in parallel on different nodes.
module load anaconda3
source "$(conda info --base)/etc/profile.d/conda.sh"
source activate methylseqnet-reproducibility

DATASET_SPLITS=(
    "train"
    "valid"
    "test"
)

CONFIG_DIR=$(methylseqnet-repro-path configs)

CONFIG_FILES=(
    "$CONFIG_DIR/preprocess/preprocess_basenji2_atlas.gin"
    "$CONFIG_DIR/preprocess/preprocess_basenji2_long_read_cell_lines_unphased.gin"
    "$CONFIG_DIR/preprocess/preprocess_basenji2_long_read_cell_lines_phased_masked.gin"
    "$CONFIG_DIR/preprocess/preprocess_basenji2_short_read_cell_lines.gin"
)

# Get the split and config for this array task
DATASET_SPLIT=${DATASET_SPLITS[$((SLURM_ARRAY_TASK_ID % ${#DATASET_SPLITS[@]}))]}
CONFIG_FILE=${CONFIG_FILES[$((SLURM_ARRAY_TASK_ID / ${#DATASET_SPLITS[@]}))]}

methylseqnet-preprocess --config $CONFIG_FILE --subset $DATASET_SPLIT
