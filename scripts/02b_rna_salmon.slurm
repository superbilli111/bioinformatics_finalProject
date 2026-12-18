#!/bin/bash
#SBATCH --job-name=rna_salmon
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=logs/02b_%j.out
#SBATCH --error=logs/02b_%j.err

# ===== SETTINGS =====
BASE=$WORK/csce871
FASTQ=$BASE/data/raw/fastq
REF=$BASE/data/ref
OUT=$BASE/data/processed/salmon
GENCODE=M36                     # check latest at gencodegenes.org/mouse
USE_DECOYS=false                # true = more accurate, ~1-2 h longer index build
THREADS=$SLURM_CPUS_PER_TASK
# ====================

set -euo pipefail
mkdir -p "$REF" "$OUT" logs

# Salmon: use HCC module if present, else conda env
if module load salmon 2>/dev/null; then
  echo "Using salmon module"
else
  module load anaconda
  conda env list | grep -q '^salmon ' || conda create -y -n salmon -c conda-forge -c bioconda salmon
  source activate salmon
fi
salmon --version

# 1. Reference
cd "$REF"
GC=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_${GENCODE}
[ -f transcripts.fa.gz ] || wget -q -O transcripts.fa.gz "$GC/gencode.v${GENCODE}.transcripts.fa.gz"

# tx2gene for tximport: transcript_id, gene_id, gene_name
zcat transcripts.fa.gz | grep '^>' | sed 's/^>//' | awk -F'|' 'BEGIN{OFS="\t"; print "tx","gene_id","gene_name"} {print $1,$2,$6}' > tx2gene.tsv

# 2. Index
if [ ! -d salmon_index ]; then
  if [ "$USE_DECOYS" = true ]; then
    [ -f genome.fa.gz ] || wget -q -O genome.fa.gz "$GC/GRCm39.primary_assembly.genome.fa.gz"
    zcat genome.fa.gz | grep '^>' | cut -d ' ' -f1 | sed 's/>//' > decoys.txt
    cat transcripts.fa.gz genome.fa.gz > gentrome.fa.gz
    salmon index -t gentrome.fa.gz -d decoys.txt -i salmon_index -p "$THREADS"
  else
    salmon index -t transcripts.fa.gz -i salmon_index -p "$THREADS"
  fi
fi

# 3. Quantify each run (handles single- or paired-end)
cd "$FASTQ"
tail -n +2 runs.tsv | cut -f1 | while read -r run; do
  if [ -f "$OUT/$run/quant.sf" ]; then echo "SKIP $run (done)"; continue; fi
  if [ -f "${run}_1.fastq.gz" ] && [ -f "${run}_2.fastq.gz" ]; then
    READS="-1 ${run}_1.fastq.gz -2 ${run}_2.fastq.gz"
  else
    READS="-r ${run}.fastq.gz"
  fi
  salmon quant -i "$REF/salmon_index" -l A $READS \
    --validateMappings --gcBias --seqBias -p "$THREADS" -o "$OUT/$run"
done

# 4. Checks
cp "$REF/tx2gene.tsv" "$FASTQ/runs.tsv" "$OUT/"
echo "Mapping rates (expect > 70%):"
for d in "$OUT"/*/; do
  run=$(basename "$d")
  rate=$(grep -o '"percent_mapped": [0-9.]*' "$d/aux_info/meta_info.json" | awk '{print $2}')
  status=$(awk -v r="$rate" 'BEGIN{print (r>70)?"PASS":"WARN"}')
  echo "$status $run ${rate}%"
done
