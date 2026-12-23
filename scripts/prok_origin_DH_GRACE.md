# Running prok_origin_DH.sh on Grace (TAMU HPRC)

2026-12-18; updated 2026-12-22 after the first full run (every job exit 0). Steps D–H of the prokaryote-origin plan: reference genomes, the nr
database, transcript composition, Tiara, mapping to symbiont genomes, and gene trees.
Each step is a line of evidence for symbiont, contamination or HGT, read on its own.

Files (all in `scripts/`): `prok_origin_DH.sh` (the steps), `prok_origin_DH.slurm`
(submits one step), `reference_genomes_manifest.tsv` (103 references: 97 genome assemblies, 74 bacterial, 10 archaeal and 13 eukaryotic, plus 6 *Anaeramoeba* 18S sequences; the `domain` column says which). The eukaryotes are 4 host genomes (3 *Anaeramoeba*, *Lenisia limosa*) and, in tier `6_eukaryote_relatives`, genomes for or near our high-A anaerobes: 2 *Barthelona*, *Pelomyxa schiedti*, the Muranotrichea ciliate *Spirorhynchus verrucosus*, and 5 free-living metamonads (*Kipferlia*, *Carpediemonas*, *Aduncisulcus*, *Hexamita*, *Paratrimastix*). To add a genome, add a row with its accession and domain.

Grace facts used below (HPRC docs): compute nodes have no internet (`module load
WebProxy` gives them a proxy); data transfer nodes are grace-dtn1/grace-dtn2; nodes
have 48 cores and 384 GB; partitions short 2 h (default), medium 1 d, long 7 d,
xlong 21 d; `$HOME` is 10 GB, `$SCRATCH` 1 TB / 250k files (`showquota`); `myproject`
lists your accounts; load conda with `module load Anaconda3` and `source activate`,
never `conda init`.

Learned in the December 2026 run: WebProxy did not reach NCBI's FTP site from compute
nodes, so run `download` and `db_download` on a login node or grace-dtn1 (inside `tmux`).
SLURM on Grace needs `--nodes=1 --ntasks=1` and rejects `--wrap`.

---

## 1. On your Mac: make the ID lists

```bash
cd ~/Desktop/Projects/microbes-need-frenemies
Rscript scripts/prok_origin_ABC.R
ls output-tables/prok_origin/ids/
# expect 5 files, including ids_tree_orfs_priority.csv (new)
```

## 2. Copy scripts and IDs to Grace

Everything runs in, and writes to, the lab's group scratch: `/scratch/group/hu-lab/frenemies/prok_origin` (the script's default `WD`).

```bash
# on your Mac
cd ~/Desktop/Projects/microbes-need-frenemies
ssh skhu@grace.hprc.tamu.edu 'mkdir -p /scratch/group/hu-lab/frenemies/prok_origin/ids /scratch/group/hu-lab/frenemies/prok_origin/logs'
# this overwrites the Grace copies: if you edited prok_origin_DH.sh on Grace, copy it back first
# (the repo copy matches the 2026-12-22 Grace run)
rsync -av scripts/prok_origin_DH.sh scripts/prok_origin_DH.slurm scripts/reference_genomes_manifest.tsv \
  scripts/classify_trees.py scripts/rebuild_pep.sh scripts/translate_cds.py scripts/nr_md5.slurm \
  skhu@grace.hprc.tamu.edu:/scratch/group/hu-lab/frenemies/prok_origin/
rsync -av output-tables/prok_origin/ids/ skhu@grace.hprc.tamu.edu:/scratch/group/hu-lab/frenemies/prok_origin/ids/
```

## 3. Conda environments (once, on a login node)

```bash
module purge
module load Anaconda3            # `module spider Anaconda3` lists versions
# keep environments and package caches out of the 10 GB home
conda config --add envs_dirs $SCRATCH/conda/envs
conda config --add pkgs_dirs $SCRATCH/conda/pkgs
conda create -y -n prokorigin -c conda-forge -c bioconda \
  ncbi-datasets-cli entrez-direct seqkit blast diamond mafft trimal iqtree \
  bowtie2 samtools python wget unzip
conda create -y -n tiara -c conda-forge tiara      # own env: old Python/PyTorch pins
```

The script finds Tiara in the sibling env by itself (`envs/tiara/bin/tiara`).

## 4. Point the script at the data

The eukrhythmic output is already on Grace (path from `R/hprc/02_run_tximport_HPRC.R`),
and that is the script's default `EUK`. Find the two FASTA files the IDs refer to,
and the trimmed reads:

```bash
EUK=/scratch/group/hu-lab/frenemies/euk-metaT-eukrhythmic-output
ls $EUK
# big FASTA / peptide files, smallest to largest
find $EUK -maxdepth 3 \( -name "*.pep" -o -name "*.fasta" -o -name "*.fa" \) -size +100M \
  -printf "%s\t%p\n" | sort -n
# does a candidate contain our IDs? (prints the header if yes)
cd /scratch/group/hu-lab/frenemies/prok_origin
grep -m1 -F "$(head -1 ids/ids_target_orfs.txt)" <candidate.pep>
grep -m1 -F "$(head -1 ids/ids_target_transcripts.txt)" <candidate.fasta>
# trimmed reads (pairs named ..._1.<ext>/_2.<ext> or _R1_/_R2_)
find /scratch/group/hu-lab/frenemies -maxdepth 4 -name "*.f*q.gz" | head
```

Then edit the three `CHANGE_ME` lines near the top of `/scratch/group/hu-lab/frenemies/prok_origin/prok_origin_DH.sh`
(`nano prok_origin_DH.sh`): `TX_FASTA`, `PEP_FASTA`, `READS_DIR`.

If the reads are not on Grace (the raw reads were on Poseidon,
`/vortexfs1/omics/huber/data/frenemies-euk-metaT-nov2022/`), copy them over, or skip
`composition` for now. Nothing else needs the reads.

## 5. Check

```bash
cd /scratch/group/hu-lab/frenemies/prok_origin
module load Anaconda3; source activate prokorigin
bash prok_origin_DH.sh check
```

Every line should read `ok`, except `NR_DMND`/`NODES` until step 8. The two `id check`
lines must read `20 of the first 20`. If they read 0, the FASTA paths are wrong.

## 6. Reference genomes (needs internet)

```bash
sbatch -p short -t 02:00:00 -c 4 --mem 16G prok_origin_DH.slurm download
```

The wrapper loads `WebProxy` for this step, but in December 2026 that failed; run
`bash prok_origin_DH.sh download` on a login node instead. Optional: add
`--account=<number from myproject>` to any sbatch line, or set it once in the
`.slurm` file.

## 7. Toy run (about an hour of queue + run; do this before the database)

Tests every step on real inputs: 3 priority KOs, their tree ORFs, 30 targets,
30 controls, one read library (first 200,000 pairs), and the reference proteins in place
of nr. Toy tree tips have no domain labels, because the reference db has no taxonomy.

```bash
cd /scratch/group/hu-lab/frenemies/prok_origin
TOY=1 bash prok_origin_DH.sh toy_setup
TOY=1 bash prok_origin_DH.sh check
# extract first; the other four start when it succeeds
jid=$(TOY=1 sbatch --parsable -p short -t 02:00:00 -c 8 --mem 32G prok_origin_DH.slurm extract)
for s in composition tiara map phylo; do
  TOY=1 sbatch --dependency=afterok:$jid -p short -t 02:00:00 -c 8 --mem 32G prok_origin_DH.slurm $s
done
squeue -u $USER
```

Read `logs/prokDH-<jobid>.out`. A pass looks like `seqs/...: N of N ids`,
`libraries mapped: 1`, `trees: 3 of 3 KOs; skipped 0; failed 0`. Toy outputs are in
`/scratch/group/hu-lab/frenemies/prok_origin/toy/`.

## 8. nr database (once; the slow part)

A lab resource, built once, in `/scratch/group/hu-lab/databases/ncbi_nr` (the script's default `DB_DIR`).
Other projects point `NR_DMND` at `/scratch/group/hu-lab/databases/ncbi_nr/nr.dmnd` and `NODES` at
`/scratch/group/hu-lab/databases/ncbi_nr/nodes.dmp`.

Disk: the April 2025 `nr.dmnd` was 349 GB (Roberts lab notebook), and `nr.gz` must sit
beside it until the build finishes. Plan for roughly 0.7 TB (my estimate). Check the
group's free space first with `df -h /scratch/group/hu-lab` and `showquota`.

Contents: NCBI nr, so every NCBI taxon (Bacteria, Archaea, eukaryotes, viruses), with
identical sequences merged into one entry. It leaves out environmental WGS samples (most
MAGs) and unannotated transcriptome (TSA) assemblies, so protists are thinner than
they are in reality. `download_date.txt` records the version for Methods.

```bash
mkdir -p /scratch/group/hu-lab/databases/ncbi_nr
cd /scratch/group/hu-lab/frenemies/prok_origin
# download: on a login node or grace-dtn1, inside tmux (WebProxy failed from compute nodes)
bash prok_origin_DH.sh db_download
# after it finishes: build (whole node)
sbatch -p long -t 4-00:00:00 prok_origin_DH.slurm db_build
```

When `db_build` ends, check `diamond dbinfo` in its log. Then `nr.gz` can go.

December 2026 build: 8,242 s (2.3 h) on one node; 707,028,945 sequences, 97.9% with a
taxid; `nr.dmnd` 350 GB. `nr.gz` was the 7 Feb 2024 release, the last one: NCBI stopped
posting BLAST FASTA files on FTP in April 2024 and points to `blastdbcmd` on the
preformatted BLAST databases instead. A newer nr therefore means extracting FASTA from
the BLAST `nr` database first; state the release in Methods either way.

## 9. Full run

```bash
cd /scratch/group/hu-lab/frenemies/prok_origin
S="-p short -t 02:00:00 -c 8 --mem 32G"
ext=$(sbatch --parsable $S prok_origin_DH.slurm extract)
sbatch --dependency=afterok:$ext       prok_origin_DH.slurm composition   # medium, 1 day
sbatch --dependency=afterok:$ext $S    prok_origin_DH.slurm tiara
sbatch --dependency=afterok:$ext $S    prok_origin_DH.slurm map
srch=$(sbatch --parsable --dependency=afterok:$ext prok_origin_DH.slurm phylo_search)   # medium, 1 day
sbatch --dependency=afterok:$srch -p long -t 3-00:00:00 prok_origin_DH.slurm phylo_trees
```

December 2026 run times: composition 8 h 43 min, phylo_search 1 h 15 min, phylo_trees
10 h 28 min (long partition). Every step is safe to resubmit.
`phylo_trees` skips finished trees and IQ-TREE resumes from its checkpoint, so a
timed-out job just gets resubmitted.

| step | what it does | default resources |
|---|---|---|
| extract | pulls target/control transcripts and ORFs | short |
| composition | poly-A tails in assemblies + read soft-clips (bowtie2) | 48 cores, 1 day |
| tiara | nuclear / organelle / prokaryote call per transcript (≥500 bp) | short |
| map | blastn vs the 97 reference genomes (≥95% id over ≥80%) + DIAMOND vs their proteins | short |
| phylo_search | DIAMOND of the ~2,400 tree ORFs vs nr, with hit sequences and taxonomy | 48 cores, 1 day |
| phylo_trees | per KO (~415): MAFFT, trimAl, IQ-TREE (LG/WAG/JTT, 1,000 UFBoot) | 48 cores = 12 trees at once |

Then the tree screen, on a login node (seconds):

```bash
module load Anaconda3; source activate prokorigin
python3 classify_trees.py phylo --nodes /scratch/group/hu-lab/databases/ncbi_nr/nodes.dmp
```

## 10. Outputs and how to read them

All under `/scratch/group/hu-lab/frenemies/prok_origin/`. Each is one line of evidence; it can point either
way, and a missing value says nothing.

| file | read as |
|---|---|
| `map/target_best_ref.tsv` | `assigned = yes`: the transcript is that genome's (≥95% nt over ≥80%). `ref_domain` Bacteria/Archaea points to symbiont or contamination. `ref_domain` Eukaryota means the gene sits in a host's genome assembly, which supports HGT once that contig is checked for eukaryotic genes (host assemblies can carry symbiont contigs). |
| `map/target_vs_refprot.tsv` | protein-level view of the same question |
| `comp/*_polyA_end.txt`, `comp/polyA_softclip_<lib>.txt` | poly-A evidence. Eukaryotic mRNA carries tails, bacterial mRNA rarely does. Compare targets with controls. |
| `comp/*_len_gc.tsv` | GC per transcript. Compare targets with eukaryotic controls in the same lineage. |
| `tiara/*_tiara.tsv` | prokarya call = sequence looks bacterial overall (weak under ~1 kb) |
| `phylo/<KO>.treefile`, `.contree`, `.iqtree` | Query tips nested inside one bacterial clade = symbiont/contamination. Query lineage on its own branch beside bacteria, other lineages' copies elsewhere = HGT candidate. |
| `phylo/tree_calls.tsv` | one screening call per query tip per KO tree (classify_trees.py; see its header). `not_in_tree` = removed at trimming, not tested. `kit_contaminant_genus` = best prokaryotic hit in a kit-contaminant genus (Salter et al. 2014) |
| `phylo/tree_calls_by_orf.tsv` | one reconciled call per ORF; `conflict` = supported trees disagree |
| `phylo/query_labels.tsv` | maps tree tips (`QUERY|<lineage>|q00012`) back to SequenceID, KO and lineage |
| `phylo/tree_inputs.tsv` | per KO: query, eukaryotic, bacterial and archaeal sequence counts |
| `logs/phylo_skipped.txt`, `logs/phylo_failed.txt` | KOs with < 4 sequences; KOs where a tool failed (see `logs/iqtree_<KO>.log`) |

Bring them back to the Mac for the R summary:

```bash
rsync -av --exclude '*.bt2' --exclude 'all_ref_genomes.n*' \
  skhu@grace.hprc.tamu.edu:/scratch/group/hu-lab/frenemies/prok_origin/{map,comp,tiara,logs} \
  output-tables/prok_origin/DH/
rsync -av --include '*/' --include '*.treefile' --include '*.contree' --include '*.iqtree' \
  --include '*.tsv' --exclude '*' \
  skhu@grace.hprc.tamu.edu:/scratch/group/hu-lab/frenemies/prok_origin/phylo/ output-tables/prok_origin/DH/phylo/
```

## Tested

Every step, in full and toy modes, ran on a synthetic set in Claude's container (3 KOs,
22 transcripts with Trinity-style IDs, 2 read libraries, a mini nr with taxonomy,
2 genomes): seqkit, BLAST 2.17, DIAMOND 2.2.9, MAFFT, trimAl, IQ-TREE 3.1.4,
bowtie2, samtools. Full run on Grace 2026-12-20/22, every job exit 0; job IDs, paths
and the porting notes are in `prok_origin_DH_methods.txt` (appendix A–H).
