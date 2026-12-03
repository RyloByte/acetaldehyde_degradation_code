# Inputs

These inputs are sufficient to reproduce the downstream microbial analyses.
`checksums.json` records the exact input and supplied-asset contents.

| File | Contents |
| --- | --- |
| `counts.tsv.gz` | Unfiltered processed read counts, 41,666 ASVs by 81 sequence profiles |
| `taxonomy.tsv.gz` | ASV taxonomy from domain through species |
| `samples.tsv` | Sample IDs, collection dates, sites and tidal metadata |
| `tree.nwk` | The phylogenetic tree used for Faith's PD |
| `sequences.fasta.gz` | Representative ASV sequences, required for PICRUSt2 |
| `rates.tsv` | Source rate table; numeric `Sample_Num` is the join key |
| `environment.tsv` | Supplied temperature/salinity records for the 62 rate-matched samples |
| `predictions/` | Verified PICRUSt2 2.6.2 predictions used by the default run |

Counts, taxonomy, sample metadata and tree were exported from the analysis's
verified phyloseq object without changing ASV/sample order or values. Sequence
records retain their source FASTA order. Input ordering is retained deliberately
for numerical and plotting reproducibility. The authority for upstream sequence
processing is the RJM pipeline; these files are its analysis inputs, not a new
raw-read processing implementation.

Environmental sequence profiles are WA5905–WA5970. The incubation series uses
WA5960 (WT), WA5974 (T1), WA5975 (T2) and WA5976 (T3). WT is the raw unamended
source sample collected before incubation and addition; it is also an
environmental sample. It is not a time-matched unamended control.

All ASV–uptake models use `Acet_Deg`, without renaming or substituting another
rate column. Other columns in `rates.tsv` are retained as source metadata and
are not alternative model responses. Temperature is in degrees Celsius and
salinity is in the supplied psu units. WA5927/sample 33 lacks salinity. Missing
values are not imputed. The sequence-profile set has 66 samples; 62 have
`Acet_Deg`, and 61 have the required salinity value.

`predictions/` contains marker copy numbers/NSTI, per-ASV EC copy predictions,
marker-normalized counts, weighted NSTI and sample-level EC predictions. The
optional `--predict` workflow regenerates these from the included sequences and
filtered count table. These are predicted functions, not measured genes or
taxon-specific uptake rates.
