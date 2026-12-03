# Reviewer revision workflow

This is the analysis and document-build code used for the acetaldehyde manuscript revision. It supersedes the legacy root scripts for the manuscript's current bacterial-only, measured-environment-adjusted results. The root scripts remain available for historical comparison and plotting.

The 16 November scripts perform the initial bacterial-only rerun, descriptive incubation and family analyses, diversity analyses, functional prediction audit/rerun, and document revision. The 18 November scripts add measured temperature/salinity adjustment, temporal sensitivity, validation, taxonomy/provenance comparisons, version inventories, updated documents and the cumulative submission packet.

## Inputs and workspace layout

Run `./reviewer_revision.sh install` from this checkout to copy these versioned script snapshots into the external workspace (the repository's parent by default; override `CLARK_WORKSPACE`). Only scripts are copied; existing scientific inputs and outputs are preserved. The analysis scripts intentionally retain the workspace-relative paths used for the verified run.

Required external inputs include:

- `results/phyloseq_dump/` count, taxonomy, sample, sequence and rebuilt-tree files, and `acetaldehyde_degradation_code/phyloseq.RData`.
- `acetaldehyde_degradation_code/rate_metadata.tsv`, plus the original analysis outputs used for historical comparisons.
- `revision_2026-11-18/outputs/salinity_temp_data.xlsx`.
- Local processing records in `ClarkLab/EstuaryMicrobiome/results/` for optional upstream/taxonomy audits.
- Original Word files `Acetaldhyderevtrackchangesv2.docx`, `Response to Reviewersv2.docx`, and `Supporting Informationacetaldehydebiolv3.docx` for document builds.
- Verified preceding revision outputs and latest v3/v4 clean document intermediates for the incremental packet builder. Document scripts also use generated edit ledgers/override JSON files in the revision audit directories. These are reproducibility artifacts, not raw-read input data.

The repository contains code and environment records, not the unpublished submission packet or a complete scientific-data archive. A fresh clone alone cannot reproduce results without these inputs. Hard-coded environment paths reflect the recorded local installation; adapt them deliberately for another machine. No script reconstructs the missing original raw-processing-to-client_ps step.

## Commands

- `./reviewer_revision.sh validate`: installs code, verifies existing temperature/salinity outputs independently and checks existing revision documents/source preservation.
- `./reviewer_revision.sh full`: runs the initial revision and measured-environment update, validation and packet build. Requires all original inputs and document intermediates. This is computationally expensive; it is not necessary just to inspect the delivered packet.
- `./reviewer_revision.sh adjust`: recomputes the measured-environment stage and packet from the verified initial outputs.
- `./reviewer_revision.sh packet`: builds the cumulative tracked and clean documents, figure PDFs and table workbook from the existing final intermediates and results.

The packet stage uses system Python with lxml, Pillow and reportlab; `pdftocairo` and Inkscape compose vector PDF panels. Rendering DOCX files for review requires LibreOffice and is a separate optional step. The table workbook writer uses Python's standard library. Scientific Python audits use the Clark environment's pandas/NumPy. Functional prediction uses the separate PICRUSt2 environment recorded in `revision_2026-11-18/environment/`.

## Statistical scope

The primary model adjusts ranked uptake and bacterial CLR ranks for site, measured temperature and salinity in 61 complete samples. Four prespecified model variants, within-site cyclic residual shifts, block-bootstrap intervals and separate BH families are retained. No positive ASV association passes BH correction in any adjustment model. The reporting threshold remains BH <0.05; the withdrawn 0.05–0.10 band is excluded.

Incubation trajectories are descriptive observations from one bottle without an unamended time-matched control. Family aggregation and PICRUSt2 predictions do not establish treatment effects or taxon-specific metabolism.

## Document comparisons

`build_submission_packet.py` compares final text, figures and tables directly with the current text of the original v2 main/response documents. The original supplied supplement is v3, not v2. The original current text is used for comparisons, while ALL pre-existing collaborator revision records are retained in the tracked files. Superseded marked paragraphs remain under new deletions alongside inserted replacements. Original files are untouched. New revisions are native Word revisions. Assertions verify every original collaborator revision payload, enforce the reviewed main/response paragraph scope, and check acceptance/rejection of our edits against revised/original current text and figure content. Supplement table row changes are tracked, and all other cumulative text edits are included.

The latest reviewed local packet is `revision_2026-11-30/submission_packet/`. The earlier 18 November packet remains unchanged as a previous delivery. It includes review notes identifying coauthor tasks still required before journal submission. The label FINAL identifies the consolidated review packet, not a claim that unfinished chemistry responses have been resolved.

## Fresh review snapshot (30 November)

The fresh revision directory contains exact original documents, a frozen analysis/document-input snapshot, scripts, audit records and its own submission packet. The new audit compares collaborator revision payloads, accept/reject text, scope, chemistry tables/figure sources, frozen data/figure hashes, workbook cells and key manuscript values. It does not rerun the scientific models. Figure 5's caption now describes its collection-date labels.

Build the new document copies from the frozen inputs:

```bash
python revision_2026-11-18/scripts/build_submission_packet.py --source-revision ../revision_2026-11-30/analysis_snapshot --packet-dir ../revision_2026-11-30/submission_packet --originals-dir ../revision_2026-11-30/originals
python revision_2026-11-30/scripts/review_fresh_packet.py ../revision_2026-11-30
```

These commands run from the repository checkout. The existing packet stage keeps its original default paths; use the explicit arguments above for the fresh directory. PDF rendering and archive/manifests are delivery steps performed after rebuilding. The fresh audit requires its frozen-input hash record and previous scope record, supplied in the revision directory's `audit/`. Historical analysis scripts retain their recorded workspace paths. `FRESH_REVIEW_REPORT.txt` distinguishes current status from the older coauthor punch list.

The publication-narrative pass removes analysis revision history from current main/supplement text while retaining methods, results and limitations. `publication_narrative.py` applies the scoped wording changes during packet builds; the packet audit verifies this expected text and preservation of collaborator revisions. The Figure 9 response cross-reference is aligned with the current caption.

On 2 December, descriptive site and seasonal MDS patterns were restored in the main Results and Discussion at the author’s request. These descriptions distinguish visual group patterns from the overall PERMANOVA tests and retain the dispersion qualification. Figures and numerical analyses are unchanged.

The author-requested microbial-section rewrite is implemented in `microbial_sections.py`, called by the publication-narrative pass. It rewrites only the main microbial Methods, Results, Discussion and Conclusions (17 paragraphs) and corrects two supporting microbial reference entries. It restores supported taxonomic and ecological detail and retains the distinction among cell counts, community differences and ASV–uptake associations. Numerical results, figures, supplementary documents and the response are unchanged. Scope and collaborator-revision preservation are checked by the packet audit.
