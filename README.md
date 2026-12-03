# Acetaldehyde estuary microbial analyses

This repository reproduces the microbial analyses, publication tables and figure
PDFs for the acetaldehyde estuary manuscript. It includes the processed ASV inputs,
sample metadata, rates, environmental covariates and fixed figure palettes. The
analysis response is **`Acet_Deg`** throughout.

## Run

```bash
conda env create -f environment/analysis.yml
conda activate acetaldehyde
python run.py all
```

Figure assembly also requires **Inkscape**, **Poppler** (`pdftocairo`) and
**Fontconfig** (`fc-match`) on `PATH`. Install **Arial** and **Times New Roman**
to preserve the publication's typography. Fonts are not distributed here. The
runner checks these requirements rather than silently substituting fonts.

The default run recomputes community statistics, incubation trajectories, all
uptake association models and figures. It uses the included PICRUSt2 per-ASV
predictions and recomputes their publication summaries. To regenerate those
EC predictions from the included sequences too:

```bash
conda env create -f environment/picrust2.yml
python run.py all --predict --output output-fresh
```

PICRUSt2 runs in its separate environment, generating the EC predictions used in
Table S2 and the sample-level enzyme summaries. Its output directory must be new.
The default analysis is complete without downloading additional scientific data;
the optional prediction run requires the reference files bundled with PICRUSt2.
Do not run multiple jobs into the same output directory.

## Review the code

| File | Purpose |
| --- | --- |
| `config.json` | Response, sample IDs, filtering, seeds, resampling and prediction settings |
| `scripts/01_prepare_data.R` | Validate inputs, filter ASVs, match uptake and covariates |
| `scripts/02_community.R` | Composition, alpha diversity, PERMANOVA, dispersion and MDS |
| `scripts/03_incubation.R` | ASV/family trajectories, display selection and pseudocount sensitivity |
| `scripts/04_uptake_associations.R` | Unadjusted and four covariate-adjusted association models |
| `scripts/05_functional_predictions.py` | PICRUSt2 inputs, enzyme table and prediction QC |
| `scripts/06_figures.R` | Publication plots, including 80% MDS data ellipses |
| `scripts/07_export.py` | Numbered vector figure panels and the Excel workbook |
| `scripts/08_validate.py` | Numerical regression checks, response-value matching and workbook checks |

`scripts/common.R` holds shared transformations and I/O. Each numbered script
can run from the repository root. `run.py` executes them in order and captures
stage logs. No manuscript documents or previous result directories are inputs.

## Outputs

- `output/tables/Submission_tables.xlsx` and its source TSVs.
- `output/figures/Figure_1.pdf` through `Figure_10.pdf`, and `Figure_S1.pdf`
  through `Figure_S6.pdf`. Individual microbial panels also have PNG previews.
- `output/intermediate/` contains computed matrices and model objects.
- `output/diagnostics/` contains sample exclusions, filtering decisions, model
  designs, software sessions, stage logs and validation results.

The chemistry figures (1–4 and S1) and chemistry tables (1, 2 and S1) are supplied
assets copied unchanged. **This repository does not recalculate chemistry
statistics or recreate those figures from chemical assay data.** See the
[output map](docs/OUTPUTS.md) and [input descriptions](data/README.md).

## Other commands

```bash
python run.py analysis                 # compute analyses and tables only
python run.py figures                  # regenerate figures/workbook from those analyses
python run.py check                    # verify existing output
python run.py all --output output-test # use a separate output directory
```

Use `--rscript /path/to/Rscript` for an existing R environment, and optionally
`--picrust2 /path/to/picrust2_pipeline.py` for an existing prediction environment.
`python run.py --help` lists the options. Only the selected output directory is
written; source data and supplied assets are read-only inputs.

## Scientific scope and verification

The workflow starts from the processed ASV exports and phylogenetic tree used in
the manuscript; it does not rerun raw-read sequencing processing. The RJM
sequence-processing pipeline is the authoritative upstream source. The
[methods notes](docs/METHODS.md) specify the downstream implementation.

Regression checks compare all 15 supplied publication TSVs against reference
signatures in `tests/expected_tables.json`, after normalizing missing-value and
Boolean notation and retaining ten significant numeric digits. Independent
checks match actual `Acet_Deg` values and sample IDs, verify salinity exclusion,
compare every workbook cell to its TSV, and require chemistry assets to remain
byte-identical. The descriptive candidate flag is named `incubation_candidate`.
The additional `predicted_EC_sample_abundance.tsv` exposes the selected enzyme
totals reconstructed from predicted copy numbers and marker-normalized counts.
See the [validation record](docs/VALIDATION.md) for the completed checks and scope.

The active repository contains only the publication workflow. Earlier scripts
remain available in Git history at `pre-publication-cleanup-2026-12-03`.
