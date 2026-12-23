#!/bin/bash
# rebuild_pep.sh -- rebuild the TransDecoder proteins for the ORFs prok_origin_DH.sh needs.
# 2026-12-20. MAD.fasta.transdecoder.pep was not copied to Grace from Poseidon; the
# gff3 TransDecoder wrote it from was, so the proteins are re-translated from
# MAD.fasta + that gff3 for the target and tree ORFs only (ids/).
# Output: $WD/pep/needed_orfs.transdecoder.pep  -> set PEP_FASTA to it.
# Run as a job (reads the 17 GB gff3 and 17 GB MAD.fasta once each):
#   sbatch -p short -t 02:00:00 -c 4 --mem 32G --nodes=1 --ntasks=1 --job-name=rebuildpep \
#     --output=logs/rebuildpep-%j.out rebuild_pep.sh     (Grace rejects --wrap)
set -uo pipefail
module purge 2>/dev/null; module load Anaconda3 2>/dev/null
source activate prokorigin || { echo "conda env prokorigin not found" >&2; exit 1; }
set -euo pipefail

WD=${WD:-/scratch/group/hu-lab/frenemies/prok_origin}
EUKOUT=${EUKOUT:-/scratch/group/hu-lab/frenemies/frenemies-eukrhythmic-run_poseidon/microbes-need-frenemies-euk-metaT/eukrhythmic-output-2022}
MAD=${MAD:-$EUKOUT/intermediate-files/03-merge/madfiltered/12-MAD/MAD.fasta}
GFF=${GFF:-/scratch/group/hu-lab/frenemies/euk-metaT-eukrhythmic-output/madfiltered/13-MAD-proteins/MAD.fasta.transdecoder.gff3}
cd "$WD"; mkdir -p pep
echo "start: $(date)"

# 1. ORF ids needed (targets plus tree ORFs) and their parent transcripts
{ cat ids/ids_target_orfs.txt; awk -F, 'NR > 1 {print $1}' ids/ids_tree_orfs.csv; } | sort -u > pep/orf_ids.txt
sed -E 's/\.p[0-9]+$//' pep/orf_ids.txt | sort -u > pep/parent_tx.txt
echo "ORFs needed: $(wc -l < pep/orf_ids.txt); parent transcripts: $(wc -l < pep/parent_tx.txt)"

# 2. CDS rows for those ORFs (fixed-string prefilter, then exact match on Parent)
LC_ALL=C grep -F -f pep/parent_tx.txt "$GFF" \
  | awk -F'\t' 'NR == FNR {want[$1]; next}
      $3 == "CDS" { p = $9; sub(/.*Parent=/, "", p); sub(/;.*/, "", p)
                    if (p in want) print $1, $4, $5, $7, $8, p }' OFS='\t' pep/orf_ids.txt - > pep/cds.tsv
echo "CDS rows found: $(wc -l < pep/cds.tsv)"

# 3. parent transcripts
seqkit grep -j "${SLURM_CPUS_PER_TASK:-4}" -f pep/parent_tx.txt "$MAD" > pep/parent_tx.fasta
echo "parent transcripts extracted: $(grep -c '^>' pep/parent_tx.fasta)"

# 4. translate
python "$WD/translate_cds.py" pep/cds.tsv pep/parent_tx.fasta > pep/needed_orfs.transdecoder.pep
n=$(grep -c '^>' pep/needed_orfs.transdecoder.pep)
echo "proteins written: $n of $(wc -l < pep/orf_ids.txt) needed"
comm -23 pep/orf_ids.txt <(grep '^>' pep/needed_orfs.transdecoder.pep | cut -c2- | sort) > pep/orfs_not_found.txt
echo "ORFs not found (pep/orfs_not_found.txt): $(wc -l < pep/orfs_not_found.txt)"

# 5. sanity check against TransDecoder's own protein length (gene Name field: len:N)
LC_ALL=C grep -F -f pep/parent_tx.txt "$GFF" | awk -F'\t' '$3 == "mRNA"' \
  | sed -E 's/.*\tID=([^;]+);.*len%3A([0-9]+).*/\1\t\2/' | sort -u > pep/td_len.tsv || true
# TransDecoder's len counts one extra position when the ORF has no stop codon
seqkit fx2tab pep/needed_orfs.transdecoder.pep \
  | awk -F'\t' '{s = $2; print $1 "\t" length(s) + (substr(s, length(s)) == "*" ? 0 : 1)}' | sort > pep/our_len.tsv
join -t$'\t' pep/our_len.tsv pep/td_len.tsv | awk -F'\t' '{n++; if ($2 != $3) bad++}
  END {printf "length check vs TransDecoder len: %d compared, %d differ\n", n, bad + 0}'
seqkit fx2tab pep/needed_orfs.transdecoder.pep | awk -F'\t' '{s = $2; sub(/\*$/, "", s); if (s ~ /\*/) n++}
  END {printf "proteins with an internal stop: %d (expect 0)\n", n + 0}'
echo "end: $(date)"
