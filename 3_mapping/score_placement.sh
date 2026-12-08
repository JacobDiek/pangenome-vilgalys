#!/bin/bash
#SBATCH --job-name=score_placement
#SBATCH --partition=batch
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=/home/jad33864/pangenome/apes/logs/%x_%j.out
#SBATCH --error=/home/jad33864/pangenome/apes/logs/%x_%j.err

# Count misplaced reads for one mapping run (after map_reads.sh):
#   1. true origin of every simulated read, on the held-out haplotype
#      (vg surject of the simulation GAM onto its own linear graph)
#   2. minimap2 alignments of the held-out region to CHM13 and to the in-graph
#      chimp, to lift those true positions onto each reference
#   3. score_placement.py: mapped vs lifted true position, per method
# Writes RUN_OUT/placement.tsv next to summary.tsv. Nothing is remapped.
#
# Usage:  sbatch 3_mapping/score_placement.sh REGION pri|alt [COVERAGE]
#   e.g.  sbatch 3_mapping/score_placement.sh HOXA pri 30

set -euo pipefail
source /home/jad33864/pangenome/apes/scripts/config.sh
set_region "${1:-}" "${2:-}"
set_run "${3:-}"
module purge
module load $MAP_MODULES minimap2/2.29-GCCcore-13.3.0 Python/3.12.3-GCCcore-13.3.0

THREADS=${SLURM_CPUS_PER_TASK:-2}
SRC=$READS/${HELD_TAG}_${REGION}          # held-out haplotype: .fa and .xg from simulate_reads.sh
TRUTH=$READS/$RUN.truth.sam               # true positions, kept with the reads
PLACE=$RUN_OUT/placement                  # liftover alignments
GIRAFFE_BAM=$RUN_OUT/giraffe.sorted.bam
BWA_CHM13_BAM=$RUN_OUT/bwa_chm13.sorted.bam
BWA_IN_BAM=$RUN_OUT/bwa_${IN_HAP}.sorted.bam

need "$SIF" "$SRC.fa" "$SRC.xg" "$SIM_GAM" "$CHM13_REF" "$IN_REF" \
     "$GIRAFFE_BAM" "$BWA_CHM13_BAM" "$BWA_IN_BAM"
mkdir -p "$PLACE"
echo "[$(date)] Scoring placement for $GRAPH_NAME $RUN (reads from $HELD_TAG)"

# ---- 1. True positions. The source graph has a single path (the held-out
#         region), so surject puts every read back where vg sim drew it.
if [[ ! -s "$TRUTH" ]]; then
    echo "[$(date)] Writing true positions: $TRUTH"
    vg surject -x "$SRC.xg" -s -t "$THREADS" "$SIM_GAM" > "$TRUTH"
fi

# ---- 2. Lift alignments: held-out region -> each reference.
#   -c          write the base-level CIGAR (cg:Z tag) the liftover walks through
#   -x asm20    assembly-to-assembly preset (same one align_regions_py.sh uses)
#   --secondary=yes -N 50 -p 0.0
#               also report other copies of duplicated blocks, however weak
#               compared with the main alignment (GYP); score_placement.py
#               keeps only secondary hits >= 10 kb, so short repeats don't count
for ref in chm13 "$IN_HAP"; do
    minimap2 -c -x asm20 --secondary=yes -N 50 -p 0.0 -t "$THREADS" \
        "$REFS/$ref.fa" "$SRC.fa" > "$PLACE/held_to_${ref}.paf"
done

# ---- 3. Score. Each method's BAM is paired with the alignment onto the
#         reference it is in coordinates of (giraffe was surjected to CHM13).
#         A read is correct if its mapped middle is within one read length of
#         its lifted true middle.
python3 -I "$APES/scripts/3_mapping/score_placement.py" \
    --truth "$TRUTH" --tol "$READ_LEN" \
    "giraffe:$GIRAFFE_BAM:$PLACE/held_to_chm13.paf" \
    "bwa_chm13:$BWA_CHM13_BAM:$PLACE/held_to_chm13.paf" \
    "bwa_${IN_HAP}:$BWA_IN_BAM:$PLACE/held_to_${IN_HAP}.paf" \
    > "$RUN_OUT/placement.tsv"

column -t "$RUN_OUT/placement.tsv"
echo "[$(date)] Done: $RUN_OUT/placement.tsv"
