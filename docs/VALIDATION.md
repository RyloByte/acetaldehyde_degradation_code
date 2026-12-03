# Reproduction checks

Checked on 3 December 2026 using the versions recorded in `environment/`.

- All 15 publication TSVs match the reference values at ten significant digits,
  including sample order, taxonomy, missing values and model summaries.
- All 62 uptake values match `Acet_Deg` in the source rate table by sample ID.
  WA5927 is the sole additional exclusion for models requiring salinity.
- The workbook's 16 sheets match every cell of their source TSVs. The additional
  sheet contains reconstructed sample-level EC predictions.
- All 11 regenerated microbial figure PDFs render identically to the publication
  figures at a maximum dimension of 1,100 pixels, including fonts and MDS ellipses.
  The five chemistry PDFs and three chemistry tables are byte-identical copies.
- Fresh PICRUSt2 placement, marker, EC prediction and EC metagenome stages reproduce
  every value in the five bundled prediction datasets after matching IDs. These
  include 888 ASVs, 3,729 per-ASV EC predictions, 886 retained ASVs and 66 samples.
  The two excluded ASVs are `sq602` and `sq633`; minimum sample read retention is
  99.595%. All 77 recorded reference-file checksums match the tested installation.

`python run.py all` runs the complete downstream workflow and its automatic
checks. Results and stage logs are written under `output/`; `python run.py check`
checks an existing run. The figure raster comparison and fresh prediction
comparison are additional release checks, not tests of biological validity.

Testing used existing Linux analysis and PICRUSt2 environments. The environment
recipes record their required versions; installation into a brand-new environment
has not been tested. Optional EC prediction stages were checked individually;
the default workflow was tested through the runner. Raw-read processing and
chemistry reconstruction are outside the validation scope.
