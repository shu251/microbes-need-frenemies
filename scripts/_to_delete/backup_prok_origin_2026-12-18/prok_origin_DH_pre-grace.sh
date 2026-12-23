#!/usr/bin/env bash
# prok_origin_DH.sh -- download references and run steps D-H of the
# prokaryote-origin plan (v2). 2026-12-16; updated 2026-12-18 for the
# all-prokaryote-matched version of prok_origin_ABC.R (one tree per KO).
# Intended for HPRC (Grace), where the eukrhythmic assemblies and reads live.
# Nothing here touches the git repo; everything is written under $WD.
#
# Run in sections (each is safe to re-run):
#   bash prok_origin_DH.sh download     # 0. reference genomes from the manifest
#   bash prok_origin_DH.sh extract      # D. pull target + control transcripts
#   bash prok_origin_DH.sh composition  # E. poly-A tails, GC
#   bash prok_origin_DH.sh tiara        # F. nuclear / organelle / prokaryote per transcript
#   bash prok_origin_DH.sh map          # H. map transcripts to symbiont / episymbiont genomes
#   bash prok_origin_DH.sh phylo        # G. one tree per KO (slowest; last)
#
# Inputs from prok_origin_ABC.R (copy output-tables/prok_origin/ids/* to $WD/ids/):
#   ids_target_transcripts.txt, ids_target_orfs.txt, ids_control_transcripts.txt,
#   ids_tree_orfs.csv (SequenceID,ko_id,lineage: most-expressed ORF per lineage x KO)
# Reference list: reference_genomes_manifest.tsv (same folder as this script).
#
# Software (one conda env):
#   mamba create -n prokorigin -c conda-forge -c bioconda \
#     ncbi-datasets-cli seqkit minimap2 blast diamond mafft trimal iqtree tiara bowtie2 samtools
set -euo pipefail

# ---- paths: EDIT for HPRC ----------------------------------------------------
WD=${WD:-/scratch/group/hu-lab/frenemies/prok_origin}
EUK=${EUK:-/scratch/group/hu-lab/frenemies/euk-metaT-eukrhythmic-output}
# Combined (clustered) transcript and protein FASTA that SequenceID / SEQ_ID refer to.
# The SequenceIDs end in "..._merged.fasta.pN", so these are the merged per-
# assembly-group files concatenated, or eukrhythmic's final clustered set. Check
# the names first:  ls $EUK | grep -i -E "merged|clustered|transdecoder"
TX_FASTA=${TX_FASTA:-$EUK/CHANGE_ME_merged_transcripts.fasta}
PEP_FASTA=${PEP_FASTA:-$EUK/CHANGE_ME_merged_transdecoder.pep}
READS_DIR=${READS_DIR:-/scratch/group/hu-lab/frenemies/CHANGE_ME_trimmed_reads}
MANIFEST=${MANIFEST:-$(dirname "$0")/reference_genomes_manifest.tsv}
THREADS=${THREADS:-16}
NR_DMND=${NR_DMND:-/scratch/data/bio/CHANGE_ME/nr.dmnd}   # DIAMOND nr; shared copy if HPRC has one

mkdir -p "$WD"/{ids,refs,seqs,comp,tiara,map,phylo,logs}
cd "$WD"

step=${1:-help}

# ---- 0. Download reference genomes -------------------------------------------
# Accessions came from NCBI Datasets / BioSample on 2026-12-16 and from
# Pavlatova et al. 2024 (SSU rRNA). Tiers are in the manifest's first column.
if [[ $step == download ]]; then
  # Assemblies (GCA_/GCF_): genome FASTA + proteins + GFF, one zip per tier
  for tier in $(cut -f1 "$MANIFEST" | tail -n +2 | sort -u); do
    awk -F'\t' -v t="$tier" '$1==t && $2 ~ /^GC[AF]_/ {print $2}' "$MANIFEST" > refs/"$tier".acc
    [[ -s refs/"$tier".acc ]] || continue
    datasets download genome accession --inputfile refs/"$tier".acc \
      --include genome,protein,gff3 --filename refs/"$tier".zip
    unzip -oq refs/"$tier".zip -d refs/"$tier"
  done
  # Nucleotide records (SSU rRNA from Pavlatova et al. 2024 and the two env. seqs)
  awk -F'\t' '$2 !~ /^GC[AF]_/ && NR>1 {print $2}' "$MANIFEST" > refs/nuccore.acc
  # efetch needs entrez-direct; datasets cannot fetch nuccore records
  if command -v efetch >/dev/null; then
    efetch -db nuccore -format fasta -id "$(paste -sd, refs/nuccore.acc)" > refs/anaeramoeba_ssu.fasta
  else
    echo "Install entrez-direct, or download refs/nuccore.acc from NCBI Nucleotide by hand." >&2
  fi
  # Genus-wide context (step G trees): RefSeq complete genomes only, to keep it small.
  # Counts on 2026-12-16: Sulfurovum 15, Sulfurimonas 24, Nitratifractor 1, Arcobacteraceae 107.
  for tx in Sulfurovum Sulfurimonas Nitratifractor Arcobacteraceae; do
    datasets download genome taxon "$tx" --assembly-source RefSeq --assembly-level complete \
      --include protein --filename refs/genus_"$tx".zip
    unzip -oq refs/genus_"$tx".zip -d refs/genus_"$tx"
  done
  # One nucleotide FASTA of every assembly, headers prefixed with the accession,
  # for minimap2 / blastn in step H.
  : > refs/all_ref_genomes.fna
  find refs -path "*ncbi_dataset/data/GC*" -name "*_genomic.fna" | while read -r f; do
    acc=$(basename "$(dirname "$f")")
    sed "s/^>/>${acc}|/" "$f" >> refs/all_ref_genomes.fna
  done
  seqkit stats refs/all_ref_genomes.fna
fi

# ---- D. Pull sequences --------------------------------------------------------
if [[ $step == extract ]]; then
  seqkit grep -f ids/ids_target_transcripts.txt  "$TX_FASTA"  > seqs/target_tx.fna
  seqkit grep -f ids/ids_control_transcripts.txt "$TX_FASTA"  > seqs/control_tx.fna
  seqkit grep -f ids/ids_target_orfs.txt          "$PEP_FASTA" > seqs/target_orfs.faa
  # TransDecoder peptide headers often carry extra fields after the id; if grep
  # finds nothing, retry with: seqkit grep -r -f <(sed 's/^/^/' ids/...)
  for f in seqs/*.f*a; do echo "$f $(grep -c '>' "$f")"; done
  # expect 77 target ORFs (2026-12-16); the transcript count is lower if ORFs share transcripts
fi

# ---- E. Poly-A tails and composition -------------------------------------------
if [[ $step == composition ]]; then
  # (1) tails kept by the assembler: >=10 A at the 3' end or >=10 T at the 5' end
  for s in target control; do
    seqkit fx2tab -n -l -g seqs/${s}_tx.fna \
      | awk -v s=$s 'BEGIN{OFS="\t"} {print s,$0}' > comp/${s}_len_gc.tsv
    seqkit grep -s -r -p "A{10,}$" seqs/${s}_tx.fna | seqkit seq -n > comp/${s}_polyA_end.txt
    seqkit grep -s -r -p "^T{10,}"  seqs/${s}_tx.fna | seqkit seq -n > comp/${s}_polyT_start.txt
  done
  # (2) assemblers trim tails, so also map reads back (bowtie2 --local keeps
  #     soft-clips) and count reads whose soft-clipped 3' end is >=10 A.
  #     All 21 libraries (targets now span every lineage and site); EDIT the glob
  #     if read files are named differently.
  cat seqs/target_tx.fna seqs/control_tx.fna > comp/tx_all.fna
  bowtie2-build -q comp/tx_all.fna comp/tx_all
  for r1 in "$READS_DIR"/*_1*.f*q.gz; do
    [[ -e $r1 ]] || continue
    r2=${r1/_1/_2}; lib=$(basename "$r1" | sed 's/_1.*//')
    bowtie2 --local -p "$THREADS" -x comp/tx_all -1 "$r1" -2 "$r2" 2> logs/bt2_$lib.log \
      | samtools view -F 4 -h - \
      | awk -v lib=$lib 'BEGIN{OFS="\t"} !/^@/ && $6 ~ /[0-9]+S$/ {
          n = $6; sub(/.*[MIDN=X]/, "", n); n = n + 0;      # trailing soft-clip length
          tail = substr($10, length($10) - n + 1);
          if (n >= 10 && tail ~ /^A+$/) print lib, $3 }' \
      | sort | uniq -c > comp/polyA_softclip_$lib.txt
  done
  # Summarise in R: share of target vs control transcripts with >=1 poly-A read,
  # GC target vs control within lineage (wilcox.test), as in plan step E.
fi

# ---- F. Tiara: nuclear / organelle / prokaryote per transcript --------------------
if [[ $step == tiara ]]; then
  # Tiara's default minimum length is 3,000 bp; most of our transcripts are shorter,
  # so lower it and treat calls under ~1 kb as weak.
  for s in target control; do
    tiara -i seqs/${s}_tx.fna -o tiara/${s}_tiara.tsv -m 500 -t "$THREADS" --probabilities
  done
fi

# ---- H. Map to symbiont and episymbiont genomes -------------------------------------
if [[ $step == map ]]; then
  makeblastdb -in refs/all_ref_genomes.fna -dbtype nucl -out refs/all_ref_genomes -parse_seqids
  blastn -query seqs/target_tx.fna -db refs/all_ref_genomes -outfmt \
    "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
    -max_target_seqs 5 -evalue 1e-20 -num_threads "$THREADS" > map/target_vs_refs.blastn.tsv
  blastn -query seqs/control_tx.fna -db refs/all_ref_genomes -outfmt \
    "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
    -max_target_seqs 5 -evalue 1e-20 -num_threads "$THREADS" > map/control_vs_refs.blastn.tsv
  # Rule (plan): >= 95% nt identity over >= 80% of the transcript to one genome
  # = that organism's transcript. Protein level as a second view:
  cat refs/*/ncbi_dataset/data/GC*/protein.faa > refs/all_ref_proteins.faa
  diamond makedb --in refs/all_ref_proteins.faa -d refs/all_ref_proteins
  diamond blastp -q seqs/target_orfs.faa -d refs/all_ref_proteins -o map/target_vs_refprot.tsv \
    --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --max-target-seqs 5 \
    --sensitive -p "$THREADS"
fi

# ---- G. Phylogenies, one per gene -------------------------------------------------
if [[ $step == phylo ]]; then
  # Hits from nr give the eukaryotic homologues (if any) that distinguish an old
  # HGT (deep branch / with other eukaryotes) from a bacterial transcript
  # (nested inside Arcobacter / Sulfurovum / Sulfurimonas).
  # Queries: the most-expressed ORF per lineage x KO (ids_tree_orfs.csv).
  tail -n +2 ids/ids_tree_orfs.csv | cut -d, -f1 | sort -u > phylo/tree_orfs.ids
  seqkit grep -f phylo/tree_orfs.ids seqs/target_orfs.faa > phylo/tree_orfs.faa
  diamond blastp -q phylo/tree_orfs.faa -d "$NR_DMND" -o phylo/tree_vs_nr.tsv \
    --outfmt 6 qseqid sseqid pident length evalue bitscore staxids sscinames sskingdoms \
    --max-target-seqs 200 --sensitive -p "$THREADS"
  tail -n +2 ids/ids_tree_orfs.csv | cut -d, -f2 | sort -u > phylo/kos.txt
  while read -r ko; do
    [[ -n $ko ]] || continue
    awk -F, -v k="$ko" 'NR>1 && $2==k {print $1}' ids/ids_tree_orfs.csv > phylo/$ko.ids
    seqkit grep -f phylo/$ko.ids phylo/tree_orfs.faa > phylo/$ko.query.faa
    # this KO's own nr hits only (not every KO's hits)
    awk -F'\t' 'NR==FNR {q[$1]; next} ($1 in q) {print $2}' phylo/$ko.ids phylo/tree_vs_nr.tsv \
      | sort -u > phylo/$ko.nr.ids
    # EDIT: pull the hit sequences from your nr FASTA, e.g.
    #   seqkit grep -f phylo/$ko.nr.ids /path/to/nr.faa > phylo/$ko.nr.faa
    cat phylo/$ko.query.faa phylo/$ko.nr.faa 2>/dev/null > phylo/$ko.in.faa || true
    n=$(grep -c '^>' phylo/$ko.in.faa || true)
    if [[ ${n:-0} -lt 4 ]]; then echo "skip $ko: ${n:-0} sequences" | tee -a logs/phylo_skipped.txt; continue; fi
    mafft --auto --thread "$THREADS" phylo/$ko.in.faa > phylo/$ko.aln
    trimal -in phylo/$ko.aln -out phylo/$ko.trim.aln -automated1
    iqtree2 -s phylo/$ko.trim.aln -m MFP -B 1000 -T AUTO --prefix phylo/$ko
  done < phylo/kos.txt
fi

[[ $step == help ]] && sed -n '2,20p' "$0"
exit 0
