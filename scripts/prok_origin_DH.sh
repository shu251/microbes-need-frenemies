#!/bin/bash
# prok_origin_DH.sh -- reference genomes, nr database and steps D-H of the
# prokaryote-origin plan (v2). 2026-12-16; updated 2026-12-18 for Grace (HPRC):
# `check`, nr database steps, priority trees, hit sequences taken from DIAMOND,
# toy mode, and the SLURM wrapper prok_origin_DH.slurm.
# Nothing here touches the git repo; everything is written under $WD.
#
# Steps, in order (each is safe to re-run):
#   check         tools, paths, inputs, disk. Run first, and again after any edit.
#   download      0.  reference genomes from the manifest            (needs internet)
#   db_download   0b. NCBI nr + taxonomy for the trees               (needs internet; hours)
#   db_build      0c. DIAMOND nr database with taxonomy              (job; hours)
#   extract       D.  pull target + control transcripts and ORFs
#   composition   E.  poly-A tails, GC                               (job; maps reads)
#   tiara         F.  nuclear / organelle / prokaryote per transcript
#   map           H.  transcripts vs symbiont / episymbiont / vent genomes
#   phylo_search  G1. DIAMOND tree ORFs vs nr                        (job)
#   phylo_trees   G2. one tree per KO: MAFFT, trimAl, IQ-TREE        (job; slowest)
#   (phylo = phylo_search then phylo_trees)
# On Grace: `check` on a login node; `download` and `db_download` on a data transfer
# node (grace-dtn1 / grace-dtn2) or as a job (the wrapper loads WebProxy, because
# compute nodes have no internet); everything else:  sbatch prok_origin_DH.slurm <step>
#
# TOY RUN (minutes; tests every step on real data before the full run):
#   TOY=1 bash prok_origin_DH.sh toy_setup      # after `download`; builds $WD/toy
#   TOY=1 sbatch -p short -t 02:00:00 prok_origin_DH.slurm <step>   # each step as above
# Toy = 3 priority KOs, their tree ORFs + 30 targets + 30 controls, 1 read library
# (first 200,000 read pairs), and the reference proteins in place of nr.
#
# Inputs from prok_origin_ABC.R (copy output-tables/prok_origin/ids/* to $WD/ids/):
#   ids_target_transcripts.txt, ids_target_orfs.txt, ids_control_transcripts.txt,
#   ids_tree_orfs.csv (all), ids_tree_orfs_priority.csv (built first; PHYLO_IDS)
# Reference list: reference_genomes_manifest.tsv, next to this script.
#
# Software (Grace: module load Anaconda3; create once, see the launch guide):
#   conda create -n prokorigin -c conda-forge -c bioconda ncbi-datasets-cli \
#     entrez-direct seqkit blast diamond mafft trimal iqtree bowtie2 samtools python wget unzip
#   conda create -n tiara -c conda-forge -c bioconda tiara      # separate: older pins
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# ---- paths: EDIT for Grace (or export them before running) --------------------
WD=${WD:-/scratch/group/hu-lab/frenemies/prok_origin}   # lab group scratch (Sarah, 2026-12-18)
# eukrhythmic output on Grace, as in R/hprc/02_run_tximport_HPRC.R
EUK=${EUK:-/scratch/group/hu-lab/frenemies/euk-metaT-eukrhythmic-output}
# Combined transcript and TransDecoder protein FASTA that SEQ_ID / SequenceID refer
# to. IDs look like rnaspades_<group>_NODE_..._<group>_merged.fasta(.pN), so these are
# the merged per-assembly-group files concatenated. Find them with
#   ls $EUK | grep -i -E "merged|clustered|transdecoder"
# Set 2026-12-20. The assemblies are not in $EUK but in the eukrhythmic run copied from
# Poseidon. MAD.fasta = the MAD-filtered merged assembly (MAD.nospace.fasta beside it
# is 2.4 GB vs 16.8 GB, apparently truncated: do not use). Its TransDecoder .pep was
# copied from Poseidon to $EUK/madfiltered/13-MAD-proteins/ on 2026-12-20; all target ORF ids present.
# (rebuild_pep.sh can re-translate the needed ORFs from the gff3 if that copy is ever lost.)
# reads/ = symlinks to the 88 true trimmed pairs in 01-setup/02-trim (that folder also
# holds <sample>.trimmed.fastq.gz copies of R1 and *.unpaired.* files, which must not be paired).
EUKRUN=${EUKRUN:-/scratch/group/hu-lab/frenemies/frenemies-eukrhythmic-run_poseidon/microbes-need-frenemies-euk-metaT/eukrhythmic-output-2022}
TX_FASTA=${TX_FASTA:-$EUKRUN/intermediate-files/03-merge/madfiltered/12-MAD/MAD.fasta}
PEP_FASTA=${PEP_FASTA:-$EUK/madfiltered/13-MAD-proteins/MAD.fasta.transdecoder.pep}
READS_DIR=${READS_DIR:-$WD/reads}
# read 1 file: ..._1.fastq.gz, ..._1.trimmed.fastq.gz, ..._R1_001.fastq.gz.
# The 1 must be followed by "." or "_NNN." so a replicate suffix (sample_1_1.trimmed...)
# is not taken for the read number (fixed 2026-12-20; the old pattern paired rep 1 R1 with rep 2 R1).
R1_RE='_(R?)1((_[0-9]{3})?\.[^_]*)$'
MANIFEST=${MANIFEST:-$SCRIPT_DIR/reference_genomes_manifest.tsv}
THREADS=${THREADS:-${SLURM_CPUS_PER_TASK:-8}}
DB_DIR=${DB_DIR:-/scratch/group/hu-lab/databases/ncbi_nr}   # lab nr db (Sarah, 2026-12-18): nr.gz, nr.dmnd, nodes.dmp, names.dmp
NR_DMND=${NR_DMND:-$DB_DIR/nr.dmnd}
NODES=${NODES:-$DB_DIR/nodes.dmp}            # used to call each tree hit's domain
TAX_FIELDS=${TAX_FIELDS-staxids sscinames}   # needs a DIAMOND db built with taxonomy
PHYLO_IDS=${PHYLO_IDS:-ids/ids_tree_orfs_priority.csv}   # ids/ids_tree_orfs.csv = all KOs
TREE_MAX_HITS=${TREE_MAX_HITS:-120}          # top nr hits per KO (by bitscore)
TREE_MAX_EUK=${TREE_MAX_EUK:-30}             # plus up to this many eukaryotic hits
TREE_THREADS=${TREE_THREADS:-4}              # threads per tree; THREADS/TREE_THREADS trees at once
BT2_LIBS=${BT2_LIBS:-0}                      # read libraries to map in `composition` (0 = all)
BT2_EXTRA=${BT2_EXTRA:-}
TIARA=${TIARA:-$(command -v tiara || echo "$(dirname "${CONDA_PREFIX:-/none}")/tiara/bin/tiara")}
IQTREE=$(command -v iqtree3 || command -v iqtree2 || command -v iqtree || true)

TOY=${TOY:-0}
if [[ $TOY == 1 ]]; then
  PARENT=$WD; WD=$WD/toy
  NR_DMND=${TOY_DMND:-$WD/refs/all_ref_proteins.dmnd}
  TAX_FIELDS=""                              # the reference-protein db has no taxonomy
  BT2_LIBS=1; BT2_EXTRA=${BT2_EXTRA:--u 200000}
fi

mkdir -p "$WD"/{ids,seqs,comp,tiara,map,phylo,logs}
[[ $TOY == 1 ]] || mkdir -p "$WD/refs"
cd "$WD"

step=${1:-help}
case $step in
  help|check|download|db_download|db_build|toy_setup|extract|composition|tiara|map|phylo|phylo_search|phylo_trees) ;;
  *) echo "unknown step: $step (bash $0 help)" >&2; exit 1 ;;
esac
[[ $step == help ]] && { sed -n '2,38p' "$SCRIPT_DIR/$(basename "$0")"; exit 0; }

# ---- check: tools, paths, inputs, disk -------------------------------------------
if [[ $step == check ]]; then
  echo "WD=$WD  TOY=$TOY  THREADS=$THREADS"
  for t in seqkit blastn makeblastdb diamond mafft trimal bowtie2 samtools python3 datasets unzip; do
    if command -v "$t" >/dev/null; then echo "ok      $t"; else echo "MISSING $t"; fi
  done
  if [[ -n $IQTREE ]]; then echo "ok      IQ-TREE ($IQTREE)"; else echo "MISSING iqtree"; fi
  if [[ -x $TIARA ]]; then echo "ok      tiara ($TIARA)"; else echo "MISSING tiara (set TIARA=/path/to/tiara)"; fi
  for v in TX_FASTA PEP_FASTA READS_DIR MANIFEST NR_DMND NODES; do
    p=${!v}
    if [[ $p == *CHANGE_ME* ]]; then echo "EDIT    $v=$p"
    elif [[ -e $p ]]; then echo "ok      $v=$p"
    else echo "missing $v=$p"; fi
  done
  for f in ids_target_transcripts.txt ids_target_orfs.txt ids_control_transcripts.txt ids_tree_orfs.csv ids_tree_orfs_priority.csv; do
    if [[ -s ids/$f ]]; then echo "ok      ids/$f ($(wc -l < "ids/$f") lines)"; else echo "missing ids/$f"; fi
  done
  if [[ -d $READS_DIR ]]; then
    n_r1=0; for f in "$READS_DIR"/*.f*q.gz; do [[ $(basename "$f") =~ $R1_RE ]] && n_r1=$((n_r1 + 1)); done
    echo "read pairs (files ending _1 or _R1) in READS_DIR: $n_r1"
  fi
  # do the IDs match the FASTA headers? (reads each FASTA once; a minute or two)
  if [[ -s ids/ids_target_transcripts.txt && -s $TX_FASTA ]]; then
    n=$(seqkit grep -f <(head -20 ids/ids_target_transcripts.txt) "$TX_FASTA" | grep -c '^>' || true)
    echo "id check: $n of the first $(head -20 ids/ids_target_transcripts.txt | wc -l) target transcript ids found in TX_FASTA"
  fi
  if [[ -s ids/ids_target_orfs.txt && -s $PEP_FASTA ]]; then
    n=$(seqkit grep -f <(head -20 ids/ids_target_orfs.txt) "$PEP_FASTA" | grep -c '^>' || true)
    echo "id check: $n of the first $(head -20 ids/ids_target_orfs.txt | wc -l) target ORF ids found in PEP_FASTA"
  fi
  df -h "$WD" | tail -1
  command -v showquota >/dev/null && showquota || true
fi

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


# ---- 0b. NCBI nr + taxonomy (internet: run on grace-dtn1/2, or as a job) ------------
# Disk: the April 2025 nr.dmnd was 349 GB; nr.gz must also fit until the build is
# checked. Check `showquota` first and ask HPRC for more scratch if needed.
if [[ $step == db_download ]]; then
  mkdir -p "$DB_DIR"; cd "$DB_DIR"
  wget -c -nv https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz
  wget -c -nv https://ftp.ncbi.nlm.nih.gov/blast/db/FASTA/nr.gz.md5 || true
  if [[ -s nr.gz.md5 ]]; then md5sum -c nr.gz.md5; else echo "no md5 file; skipped the checksum"; fi
  wget -c -nv https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/accession2taxid/prot.accession2taxid.FULL.gz
  wget -c -nv https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdmp.zip
  unzip -o taxdmp.zip nodes.dmp names.dmp
  date +%F > download_date.txt
  ls -lh
fi

# ---- 0c. DIAMOND nr with taxonomy (job: hours) --------------------------------------
if [[ $step == db_build ]]; then
  cd "$DB_DIR"
  for f in nr.gz prot.accession2taxid.FULL.gz nodes.dmp names.dmp; do
    [[ -s $f ]] || { echo "missing $DB_DIR/$f (run db_download)" >&2; exit 1; }
  done
  diamond makedb --in nr.gz -d nr --taxonmap prot.accession2taxid.FULL.gz \
    --taxonnodes nodes.dmp --taxonnames names.dmp -p "$THREADS"
  diamond dbinfo -d nr.dmnd
  echo "Built $DB_DIR/nr.dmnd. Once dbinfo looks right, nr.gz can be deleted to free space."
fi

# ---- toy: small inputs under $WD/toy (TOY=1) ---------------------------------------
if [[ $step == toy_setup ]]; then
  [[ $TOY == 1 ]] || { echo "run as: TOY=1 bash $0 toy_setup" >&2; exit 1; }
  for f in ids_target_transcripts.txt ids_target_orfs.txt ids_control_transcripts.txt ids_tree_orfs_priority.csv; do
    [[ -s $PARENT/ids/$f ]] || { echo "missing $PARENT/ids/$f (copy ids/ first)" >&2; exit 1; }
  done
  [[ -d $PARENT/refs ]] || { echo "run \`bash $0 download\` first (toy uses its genomes)" >&2; exit 1; }
  [[ -L refs ]] || { rmdir refs 2>/dev/null || true; ln -s "$PARENT/refs" refs; }
  # 3 priority KOs with >= 2 tree ORFs, and every tree ORF for them
  tail -n +2 "$PARENT/ids/ids_tree_orfs_priority.csv" | cut -d, -f2 | sort | uniq -c \
    | awk '$1 >= 2 {print $2}' | head -3 > ids/toy_kos.txt
  { head -1 "$PARENT/ids/ids_tree_orfs_priority.csv"
    tail -n +2 "$PARENT/ids/ids_tree_orfs_priority.csv" | awk -F, 'NR==FNR {k[$1]; next} ($2 in k)' ids/toy_kos.txt -
  } > ids/ids_tree_orfs_priority.csv
  cp ids/ids_tree_orfs_priority.csv ids/ids_tree_orfs.csv
  { tail -n +2 ids/ids_tree_orfs_priority.csv | cut -d, -f1; head -30 "$PARENT/ids/ids_target_orfs.txt"; } \
    | sort -u > ids/ids_target_orfs.txt
  # a transcript id is its ORF id without the trailing .pN
  { sed 's/\.p[0-9]*$//' ids/ids_target_orfs.txt; head -30 "$PARENT/ids/ids_target_transcripts.txt"; } \
    | sort -u > ids/ids_target_transcripts.txt
  head -30 "$PARENT/ids/ids_control_transcripts.txt" > ids/ids_control_transcripts.txt
  if [[ ! -s refs/all_ref_proteins.dmnd ]]; then
    cat refs/*/ncbi_dataset/data/GC*/protein.faa > refs/all_ref_proteins.faa
    diamond makedb --in refs/all_ref_proteins.faa -d refs/all_ref_proteins -p "$THREADS"
  fi
  wc -l ids/*
  echo "Toy inputs ready in $WD. Next: TOY=1 bash $0 check"
fi

# ---- D. Pull sequences --------------------------------------------------------
if [[ $step == extract ]]; then
  seqkit grep -f ids/ids_target_transcripts.txt  "$TX_FASTA"  > seqs/target_tx.fna
  seqkit grep -f ids/ids_control_transcripts.txt "$TX_FASTA"  > seqs/control_tx.fna
  seqkit grep -f ids/ids_target_orfs.txt "$PEP_FASTA" | sed '/^>/!s/\*//g' > seqs/target_orfs.faa
  # TransDecoder peptide headers often carry extra fields after the id; seqkit grep
  # matches the first word. If a count is 0, compare `head -1` of the FASTA with ids/.
  for pair in target_tx.fna:ids_target_transcripts.txt control_tx.fna:ids_control_transcripts.txt target_orfs.faa:ids_target_orfs.txt; do
    f=${pair%%:*}; i=${pair##*:}
    echo "seqs/$f: $(grep -c '^>' "seqs/$f" || true) of $(wc -l < "ids/$i") ids"
  done
fi

# ---- E. Poly-A tails and composition -------------------------------------------
if [[ $step == composition ]]; then
  # (1) tails kept by the assembler: >=10 A at the 3' end or >=10 T at the 5' end
  for s in target control; do
    seqkit fx2tab -n -l -g seqs/${s}_tx.fna \
      | awk -v s=$s 'BEGIN{OFS="\t"} {print s,$0}' > comp/${s}_len_gc.tsv
    # (seqkit splits -p on commas unless the pattern is wrapped in double quotes)
    seqkit grep -s -r -p '"A{10,}$"' seqs/${s}_tx.fna | seqkit seq -n -i > comp/${s}_polyA_end.txt
    seqkit grep -s -r -p '"^T{10,}"'  seqs/${s}_tx.fna | seqkit seq -n -i > comp/${s}_polyT_start.txt
    echo "$s: $(wc -l < comp/${s}_polyA_end.txt) with a 3' A tail, $(wc -l < comp/${s}_polyT_start.txt) with a 5' T run, of $(grep -c '^>' seqs/${s}_tx.fna)"
  done
  # (2) assemblers trim tails, so also map reads back (bowtie2 --local keeps
  #     soft-clips) and count reads with >= 10 soft-clipped A at the alignment's
  #     3' end (A3: transcript in sense orientation) or >= 10 soft-clipped T at its
  #     5' end (T5: transcript assembled antisense).
  #     Read 1 / read 2 files are paired by name (R1_RE above).
  cat seqs/target_tx.fna seqs/control_tx.fna > comp/tx_all.fna
  bowtie2-build -q comp/tx_all.fna comp/tx_all
  n_lib=0
  for r1 in "$READS_DIR"/*.f*q.gz; do
    b=$(basename "$r1")
    [[ $b =~ $R1_RE ]] || continue               # R1 = name ends _1.<ext> or _R1_001.<ext>
    lib=${b%"${BASH_REMATCH[0]}"}
    r2=$(dirname "$r1")/${lib}_${BASH_REMATCH[1]}2${BASH_REMATCH[2]}
    [[ -e $r2 ]] || { echo "no mate for $r1 (expected $r2); skipped" >&2; continue; }
    n_lib=$((n_lib + 1)); (( BT2_LIBS > 0 && n_lib > BT2_LIBS )) && break
    # shellcheck disable=SC2086
    bowtie2 --local -p "$THREADS" $BT2_EXTRA -x comp/tx_all -1 "$r1" -2 "$r2" 2> logs/bt2_$lib.log \
      | samtools view -F 4 -h - \
      | awk -v lib=$lib 'BEGIN{OFS="\t"} !/^@/ {
          if ($6 ~ /[0-9]+S$/) {                            # trailing soft-clip
            n = $6; sub(/.*[MIDN=X]/, "", n); n = n + 0
            if (n >= 10 && substr($10, length($10) - n + 1) ~ /^A+$/) print lib, $3, "A3" }
          if ($6 ~ /^[0-9]+S/) {                            # leading soft-clip
            n = $6; sub(/S.*/, "", n); n = n + 0
            if (n >= 10 && substr($10, 1, n) ~ /^T+$/) print lib, $3, "T5" } }' \
      | sort | uniq -c > comp/polyA_softclip_$lib.txt
  done
  echo "libraries mapped: $(ls comp/polyA_softclip_*.txt 2>/dev/null | wc -l)"
  # Summarise in R: share of target vs control transcripts with >=1 poly-A read,
  # GC target vs control within lineage (wilcox.test), as in plan step E.
fi

# ---- F. Tiara: nuclear / organelle / prokaryote per transcript --------------------
if [[ $step == tiara ]]; then
  # Tiara's default minimum length is 3,000 bp; most of our transcripts are shorter,
  # so lower it and treat calls under ~1 kb as weak.
  for s in target control; do
    "$TIARA" -i seqs/${s}_tx.fna -o tiara/${s}_tiara.tsv -m 500 -t "$THREADS" --probabilities
  done
fi

# ---- H. Map to symbiont, episymbiont and vent genomes ---------------------------------
if [[ $step == map ]]; then
  # no -parse_seqids: it refuses contig ids over 50 characters, common in MAG assemblies
  makeblastdb -in refs/all_ref_genomes.fna -dbtype nucl -out map/all_ref_genomes
  for s in target control; do
    blastn -query seqs/${s}_tx.fna -db map/all_ref_genomes -outfmt \
      "6 qseqid sseqid pident length qlen slen evalue bitscore qcovs" \
      -max_target_seqs 5 -evalue 1e-20 -num_threads "$THREADS" > map/${s}_vs_refs.blastn.tsv
    # Rule (plan): >= 95% nt identity over >= 80% of the transcript to one genome
    # = that organism's transcript. Best hit per transcript, by bitscore. Organism and
    # domain come from the manifest: a Bacteria/Archaea genome points to symbiont or
    # contamination; a Eukaryota (host) genome means the gene sits in a eukaryote's
    # assembly (HGT evidence, once the contig is checked for symbiont contamination).
    awk -F'\t' 'BEGIN{OFS="\t"}
      FNR == NR { if (FNR > 1) { org[$2] = $3; dom[$2] = $NF }; next }
      { if (!($1 in bs) || $8 > bs[$1]) { ref[$1]=$2; pid[$1]=$3; cov[$1]=$9; bs[$1]=$8 } }
      END { print "qseqid","best_ref","ref_organism","ref_domain","pident","qcovs","bitscore","assigned";
            for (q in ref) { a = ref[q]; sub(/\|.*/, "", a)
              print q, ref[q], (a in org ? org[a] : "NA"), (a in dom ? dom[a] : "NA"),
                    pid[q], cov[q], bs[q], (pid[q] >= 95 && cov[q] >= 80) ? "yes" : "no" } }' \
      "$MANIFEST" map/${s}_vs_refs.blastn.tsv > map/${s}_best_ref.tsv
    echo "$s transcripts assigned to a reference genome: $(awk -F'\t' 'NR>1 && $8=="yes"' map/${s}_best_ref.tsv | wc -l) of $(grep -c '^>' seqs/${s}_tx.fna)" \
         "(by domain: $(awk -F'\t' 'NR>1 && $8=="yes" {n[$4]++} END {for (d in n) printf "%s %d; ", d, n[d]}' map/${s}_best_ref.tsv))"
  done
  # Protein level as a second view
  if [[ ! -s refs/all_ref_proteins.dmnd ]]; then
    cat refs/*/ncbi_dataset/data/GC*/protein.faa > refs/all_ref_proteins.faa
    diamond makedb --in refs/all_ref_proteins.faa -d refs/all_ref_proteins -p "$THREADS"
  fi
  diamond blastp -q seqs/target_orfs.faa -d refs/all_ref_proteins -o map/target_vs_refprot.tsv \
    --outfmt 6 qseqid sseqid pident length qlen slen evalue bitscore --max-target-seqs 5 \
    --sensitive -p "$THREADS"
fi

# ---- G1. Tree ORFs vs nr (one DIAMOND job) --------------------------------------------
# Hits from nr give the eukaryotic homologues (if any) that tell an old HGT (deep
# branch / with other eukaryotes) from a bacterial transcript (nested in a genus).
# full_sseq stores each hit's whole sequence, so no nr FASTA is needed later.
if [[ $step == phylo_search || $step == phylo ]]; then
  [[ -s $NR_DMND ]] || { echo "no DIAMOND database at NR_DMND=$NR_DMND (db_download + db_build, or set NR_DMND)" >&2; exit 1; }
  [[ -s $PHYLO_IDS ]] || { echo "missing $PHYLO_IDS" >&2; exit 1; }
  tail -n +2 "$PHYLO_IDS" | cut -d, -f1 | sort -u > phylo/tree_orfs.ids
  seqkit grep -f phylo/tree_orfs.ids seqs/target_orfs.faa > phylo/tree_orfs.faa
  echo "tree query ORFs: $(grep -c '^>' phylo/tree_orfs.faa || true) found of $(wc -l < phylo/tree_orfs.ids) listed"
  # shellcheck disable=SC2086
  diamond blastp -q phylo/tree_orfs.faa -d "$NR_DMND" -o phylo/tree_vs_nr.tsv \
    --outfmt 6 qseqid sseqid pident length evalue bitscore full_sseq $TAX_FIELDS \
    --max-target-seqs 200 --sensitive -p "$THREADS" ${DIAMOND_EXTRA:-}
  echo "hits: $(wc -l < phylo/tree_vs_nr.tsv)"
fi

# ---- G2. One tree per KO -----------------------------------------------------------
# Per KO: its query ORFs (every lineage's tree ORF), the TREE_MAX_HITS best nr hits
# across those queries, plus up to TREE_MAX_EUK eukaryotic hits further down the list.
# Then MAFFT --auto, trimAl -automated1, IQ-TREE (ModelFinder over LG/WAG/JTT, 1,000
# ultrafast bootstraps). KOs with < 4 sequences are skipped (logs/phylo_skipped.txt).
if [[ $step == phylo_trees || $step == phylo ]]; then
  [[ -n $IQTREE ]] || { echo "IQ-TREE not found" >&2; exit 1; }
  [[ -s phylo/tree_vs_nr.tsv ]] || { echo "run phylo_search first" >&2; exit 1; }
  python3 - "$PHYLO_IDS" phylo/tree_orfs.faa phylo/tree_vs_nr.tsv "$NODES" phylo "$TREE_MAX_HITS" "$TREE_MAX_EUK" <<'PY'
import collections, csv, os, re, sys
ids_csv, q_faa, tsv, nodes, outdir, max_hits, max_euk = sys.argv[1:8]
max_hits, max_euk = int(max_hits), int(max_euk)
def safe(s, n):
    return re.sub(r"[^A-Za-z0-9_.|-]+", "_", s)[:n].strip("_")
# queries per KO
q2ko, q2lin = collections.defaultdict(list), {}      # an ORF can carry more than one KO
with open(ids_csv, newline="") as f:
    for row in csv.DictReader(f):
        if row["ko_id"] not in q2ko[row["SequenceID"]]:
            q2ko[row["SequenceID"]].append(row["ko_id"])
        q2lin[row["SequenceID"]] = row.get("lineage") or ""
all_kos = sorted({k for ks in q2ko.values() for k in ks})
# query sequences
seqs, name = {}, None
with open(q_faa) as f:
    for line in f:
        line = line.rstrip("\n")
        if line.startswith(">"):
            name = line[1:].split()[0]; seqs[name] = []
        elif name is not None:
            seqs[name].append(line.replace("*", ""))
seqs = {k: "".join(v) for k, v in seqs.items()}
# NCBI taxonomy parents, to call each hit's domain (works whatever the rank is named)
parent = {}
if os.path.exists(nodes):
    with open(nodes) as f:
        for line in f:
            p = line.split("\t|\t", 2)
            if len(p) >= 2:
                parent[p[0]] = p[1]
DOMAINS = {"2": "Bacteria", "2157": "Archaea", "2759": "Eukaryota", "10239": "Viruses"}
cache = {}
def domain(taxid):
    if not taxid or not parent:
        return "NA"
    t, path = taxid, []
    while t not in DOMAINS and t not in cache and t in parent and parent[t] != t and len(path) < 200:
        path.append(t); t = parent[t]
    d = DOMAINS.get(t) or cache.get(t) or "NA"
    for x in path:
        cache[x] = d
    return d
# best hit per subject within each KO
hits = collections.defaultdict(dict)
with open(tsv) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) < 7 or p[0] not in q2ko:
            continue
        s, bits, sseq = p[1], float(p[5]), p[6].replace("*", "")
        tax = p[7].split(";")[0] if len(p) > 7 else ""
        sci = p[8].split(";")[0] if len(p) > 8 else ""
        for ko in q2ko[p[0]]:
            old = hits[ko].get(s)
            if old is None or bits > old[0]:
                hits[ko][s] = (bits, tax, sci, sseq)
by_ko = collections.defaultdict(list)
for q, kos in q2ko.items():
    for ko in kos:
        if q in seqs:
            by_ko[ko].append(q)
# Transcript ids run to hundreds of characters (Trinity path=[...]) and differ only at
# the end (.p1 / .p2), so tree tips get short labels; query_labels.tsv maps them back.
labels = {q: "q%05d" % (i + 1) for i, q in enumerate(sorted(q2ko))}
with open(os.path.join(outdir, "query_labels.tsv"), "w") as fl:
    fl.write("label\tSequenceID\tko_id\tlineage\n")
    for q in sorted(q2ko):
        for ko in q2ko[q]:
            fl.write("\t".join([labels[q], q, ko, q2lin.get(q, "")]) + "\n")
with open(os.path.join(outdir, "tree_inputs.tsv"), "w") as summ:
    summ.write("ko_id\tn_query\tn_hits\tn_eukaryota\tn_bacteria\tn_archaea\tn_total\n")
    for ko in all_kos:
        qs = by_ko.get(ko, [])
        ranked = sorted(hits[ko].items(), key=lambda kv: -kv[1][0])
        pick = ranked[:max_hits]
        chosen = {s for s, _ in pick}
        pick += [kv for kv in ranked[max_hits:] if domain(kv[1][1]) == "Eukaryota"][:max_euk]
        used, out, n_dom = set(), [], collections.Counter()
        for q in qs:
            h = safe("QUERY|" + q2lin.get(q, "") + "|" + labels[q], 80)
            used.add(h); out.append(">" + h + "\n" + seqs[q] + "\n")
        for s, (bits, tax, sci, sseq) in pick:
            d = domain(tax); n_dom[d] += 1
            h = safe(d[:4] + "|" + sci + "|" + s, 120)
            while h in used:
                h += "_"
            used.add(h); out.append(">" + h + "\n" + sseq + "\n")
        with open(os.path.join(outdir, ko + ".in.faa"), "w") as fo:
            fo.writelines(out)
        summ.write("\t".join(map(str, [ko, len(qs), len(pick), n_dom["Eukaryota"], n_dom["Bacteria"],
                                       n_dom["Archaea"], len(qs) + len(pick)])) + "\n")
print("tree inputs written for", len(all_kos), "KOs; tip labels in", os.path.join(outdir, "query_labels.tsv"))
PY
  : > logs/phylo_skipped.txt; : > logs/phylo_failed.txt
  run_tree() {
    local ko=$1 n
    [[ -s phylo/$ko.treefile ]] && return 0
    n=$(grep -c '^>' "phylo/$ko.in.faa" || true)
    if (( n < 4 )); then echo "$ko: $n sequences" >> logs/phylo_skipped.txt; return 0; fi
    mafft --auto --thread "$TREE_THREADS" "phylo/$ko.in.faa" > "phylo/$ko.aln" 2> "logs/mafft_$ko.log" \
      || { echo "$ko: mafft" >> logs/phylo_failed.txt; return 0; }
    trimal -in "phylo/$ko.aln" -out "phylo/$ko.trim.aln" -automated1 > "logs/trimal_$ko.log" 2>&1 \
      || { echo "$ko: trimal" >> logs/phylo_failed.txt; return 0; }
    "$IQTREE" -s "phylo/$ko.trim.aln" -m MFP -mset LG,WAG,JTT -B 1000 -T "$TREE_THREADS" \
      --prefix "phylo/$ko" -quiet > "logs/iqtree_$ko.log" 2>&1 \
      || { echo "$ko: iqtree (see logs/iqtree_$ko.log)" >> logs/phylo_failed.txt; return 0; }
  }
  export -f run_tree; export IQTREE TREE_THREADS
  n_par=$(( THREADS / TREE_THREADS )); (( n_par >= 1 )) || n_par=1
  tail -n +2 phylo/tree_inputs.tsv | cut -f1 | xargs -P "$n_par" -I{} bash -c 'run_tree "$1"' _ {}
  echo "trees: $(ls phylo/*.treefile 2>/dev/null | wc -l) of $(( $(wc -l < phylo/tree_inputs.tsv) - 1 )) KOs;" \
       "skipped $(wc -l < logs/phylo_skipped.txt); failed $(wc -l < logs/phylo_failed.txt)"
fi
