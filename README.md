# Microbes Need Frenemies

Last updated _December 2026_

Code for the metatranscriptome analysis in "Microbes need frenemies": microeukaryotes in vent fluid, plume and background seawater at Gorda Ridge, Von Damm and Piccard.

## Analysis layout (2026-12 overhaul)

| Folder | What it holds |
|---|---|
| `scripts/` | The analysis chain, 00–08 (Quarto notebooks; see `index.qmd` for the question each answers) |
| `scripts/extras/` | Analyses outside the chain (04x, 06x, 07x), rendered by name |
| `scripts-archive/` | Pre-overhaul scripts, kept for reference; they do not run against the new helpers |
| `R/` | Helpers: `data.R`, `taxonomy.R`, `presence.R`, `kegg.R`, `stats.R`; `R/hprc/` = HPRC import scripts |
| `config/` | `params.yml` (every threshold) and `sample_metadata.csv` |
| `tests/testthat/` | Unit tests for the helpers: `testthat::test_dir("tests/testthat")` |
| `docs/` | Rendered site (GitHub Pages) |

Not tracked: `data/` (large RData), `output-tables/`, `figures/`.

Render order: 02 → 03 → 04 → 05 → 06 → 07 → 08, from the project root (`quarto render`, then `quarto render scripts/08_supp_tables.qmd`). 02 writes `data/processed/paired_L4.RData`, which every later script reads; 05 writes `output-tables/05_pair_class.csv`, which 06–08 read.

## Eukrhythmic

[Instructions for running eukrhythmic](https://eukrhythmic.readthedocs.io/en/latest/index.html).

Running on HPC with slurm.

Followed all install instructions. See examples of set up documents, _config.yaml_ and _cluster.yaml_ for running snakemake workflow.

Use python submit scripts that come packaged with eukrhythmic. Using flag **--np** to perform dry run first.

```
conda activate eukrhythmic
python submit/eukrhythmic -np # to generate dry run, ensure everything runs ok.

# To run
python submit/eukrhythmic all
```

## Files and scripts needed

1. `R/hprc/01_create_samplelist_HPRC.R`
2. `R/hprc/02_run_tximport_HPRC.R`
3. `R/hprc/03_compile_dfs_HPRC.R`

## Local & remote workflow for data analysis

### Make local changes

Add new changes to the git repo. Watch memory usage and keep large files separate. Add commit messages to annotate changes.
```
git add <newly-changed-files>
git commit -m "I changed my files!"
```

Return to remote:

Stay on branch on remote. But you can pull changes from main to your branch.
```
git pull origin main
```
Uploaded to a local staging area where you can render (For quarto github page) and keep modifying. When ready, push it to the main repository.
```
git push
```

### Make changes remotely

First make sure local repo and remote are up to date.

```
git pull
```

You have the option to create a remote branch. Then merge the changes later.

```
git add <newly-changed-files>
git commit -m "I changed my files!"
```
