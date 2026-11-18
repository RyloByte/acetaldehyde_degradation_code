# Acetaldehyde Degradation Correlation Analysis R Workflow

> **Manuscript reviewer revision:** The current submission analyses and cumulative document-build code are documented in [REVIEWER_REVISION.md](REVIEWER_REVISION.md). The workflow below describes the earlier root-script analysis.


This repository contains the current command-line workflow used to rebuild the active Acetaldehyde Degradation Correlation analysis outputs from exported inputs.

## Current Scope

The active workflow rebuilds (not in repo):

- `results/phyloseq_dump/`
- `results/alpha_diversity/`
- `results/beta_diversity/`
- `results/incubations/`
- `results/correlations_clr/`
- `results/picrust2_review/`

## Active Scripts

Only these scripts are part of the current reproducible workflow:

- `load_phyloseq_from_dump.R`
- `plot_alpha-div.R`
- `plot_beta-div_NMDS.R`
- `plot_incubation_taxonomy_barplots.R`
- `corr_single_spearman_analysis.R`
- `run_picrust.R`

Other scripts in the repo are legacy helpers, exploratory analyses, or side scripts and are not required to rebuild the active outputs.

## Assumptions

- Run commands from the repository root
- Build the environment from `clark_env_export.yml`
- Active scripts use `setwd()` or hard-coded absolute paths into this repository, so the repo should stay at its current location unless the scripts are edited
- External tools required on `PATH`: `ssu-align`, `ssu-mask`, `FastTree`, `picrust2_pipeline.py`, and optionally `pathway_pipeline.py`

## Required Inputs (not in repo)

These files are required to rebuild the current results:

- `results/phyloseq_dump/otu_table.tsv`
- `results/phyloseq_dump/taxonomy_table.tsv`
- `results/phyloseq_dump/sample_data.tsv`
- `results/phyloseq_dump/refseq.fasta`
- `rate_metadata.tsv`

The tree-building stage also creates:

- `results/phyloseq_dump/asv_aligned/`
- `results/phyloseq_dump/asv.tree`

## Environment

```bash
mamba env create -n clark -f ./clark_env_export.yml
mamba run -n clark Rscript --version
mamba run -n clark python --version
```

## Run Order

```bash
ssu-align --dna -f -n bacteria ./results/phyloseq_dump/refseq.fasta ./results/phyloseq_dump/asv_aligned
ssu-mask --pf 0.9999 --pt 0.9999 ./results/phyloseq_dump/asv_aligned

mamba run -n clark python - <<'PY'
from Bio import AlignIO, SeqIO
in_stk = "./results/phyloseq_dump/asv_aligned/asv_aligned.bacteria.mask.stk"
out_fa = "./results/phyloseq_dump/asv_aligned/asv_aligned.bacteria.mask.fa"
aln = AlignIO.read(in_stk, "stockholm")
SeqIO.write((rec for rec in aln), out_fa, "fasta")
print(f"Wrote {len(aln)} sequences to {out_fa}")
PY

FastTree -nt -gtr ./results/phyloseq_dump/asv_aligned/asv_aligned.bacteria.mask.fa > ./results/phyloseq_dump/asv.tree

mamba run -n clark Rscript ./load_phyloseq_from_dump.R \
  --otu ./results/phyloseq_dump/otu_table.tsv \
  --tax ./results/phyloseq_dump/taxonomy_table.tsv \
  --meta ./results/phyloseq_dump/sample_data.tsv \
  --fasta ./results/phyloseq_dump/refseq.fasta \
  --tree ./results/phyloseq_dump/asv.tree \
  --out ./results/phyloseq_dump/phyloseq_rebuilt.rds

mamba run -n clark Rscript ./plot_alpha-div.R
mamba run -n clark Rscript ./plot_beta-div_NMDS.R
mamba run -n clark Rscript ./plot_incubation_taxonomy_barplots.R
mamba run -n clark Rscript ./corr_single_spearman_analysis.R

mamba run -n clark Rscript ./run_picrust.R \
  --asv-table ./results/alpha_diversity/picrust_inputs/asv_table_filtered.tsv \
  --rep-seqs ./results/alpha_diversity/picrust_inputs/asv_rep_seqs_filtered.fasta \
  --taxonomy ./results/alpha_diversity/picrust_inputs/taxonomy_filtered.tsv \
  --outdir ./results/picrust2_review \
  --threads 8 \
  --run-pathways \
  --top-n 8 \
  --min-score 0
```

## Script Notes

`load_phyloseq_from_dump.R`

- Rebuilds `results/phyloseq_dump/phyloseq_rebuilt.rds` from OTU, taxonomy, metadata, FASTA, and tree inputs
- Also writes `phyloseq_rebuilt.rebuild_report.txt`

`plot_alpha-div.R`

- Reads `results/phyloseq_dump/phyloseq_rebuilt.rds`
- Removes samples `WA5971` through `WA5985`
- Applies the main ASV keep rule: relative abundance `> 0.0005` in at least 3 samples, or `> 0.005` in at least 1 sample
- Writes alpha plots and stats under `results/alpha_diversity/`
- Writes PICRUSt inputs under `results/alpha_diversity/picrust_inputs/`

`plot_beta-div_NMDS.R`

- Uses the same sample pruning and ASV keep rule as alpha
- Writes figures under `results/beta_diversity/figures/`
- Writes stats under `results/beta_diversity/stats/`

`plot_incubation_taxonomy_barplots.R`

- Uses incubation samples `WA5960`, `WA5974`, `WA5975`, and `WA5976`
- Uses the same abundance filter without rarefaction
- Applies CLR with pseudocount `min(nonzero) / 2`
- Writes line, heatmap, slope, stacked-bar, volcano, lollipop, and TSV outputs under `results/incubations/`
- Main plot outputs are saved as `pdf`, `png`, and `jpg`

`corr_single_spearman_analysis.R`

- Reads `results/phyloseq_dump/phyloseq_rebuilt.rds` and `rate_metadata.tsv`
- Uses incubation outputs when present
- Removes samples `WA5971` through `WA5985`
- Applies CLR with pseudocount `min(nonzero) / 2`
- Runs permutation-based Spearman testing and bootstrap confidence intervals
- Writes outputs under `results/correlations_clr/combination_analysis_candidates/` and `results/correlations_clr/combination_analysis_full/`

`run_picrust.R`

- Uses filtered exports from `results/alpha_diversity/picrust_inputs/`
- Runs `picrust2_pipeline.py` and optionally `pathway_pipeline.py`
- Writes raw outputs under `results/picrust2_review/picrust2/`
- Writes summaries and logs under `results/picrust2_review/summary/`

## Reproduction Notes

- Run the incubation script before the correlation script if you want the correlation stage to use incubation-derived candidate classifications
- Run the alpha script before `run_picrust.R`, because PICRUSt uses the filtered alpha-diversity exports
- Judge a fresh rerun against the active output directories listed above, not against the archived snapshots
- The current plotting scripts save `pdf`, `png`, and `jpg` variants for the main figures they generate

## Environment Snapshot

For package inventory, see [ENV_MANIFEST.md](./ENV_MANIFEST.md).
