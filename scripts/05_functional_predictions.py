"""Prepare PICRUSt2 inputs and summarize its per-ASV and sample-level predictions."""
import argparse
import gzip
import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--prepare-only", action="store_true")
parser.add_argument("--predictions", type=Path, default=Path("data/predictions"))
args = parser.parse_args()
config = json.loads(Path("config.json").read_text())
output = Path(os.environ.get("ACETALDEHYDE_OUTPUT", "output"))
work = output / "intermediate"
counts = pd.read_csv(work / "environmental_counts.tsv", sep="\t", index_col=0)
counts.to_csv(work / "picrust_input.tsv", sep="\t")
sequences = {}
with gzip.open("data/sequences.fasta.gz", "rt") as handle:
    for line in handle:
        if line.startswith(">"):
            name = line[1:].strip()
            sequences[name] = ""
        else:
            sequences[name] += line.strip()
assert set(counts.index) <= sequences.keys()
with (work / "picrust_input.fasta").open("w") as handle:
    for name, sequence in sequences.items():
        if name in counts.index:
            handle.write(f">{name}\n{sequence}\n")
if args.prepare_only:
    raise SystemExit(0)

predictions = args.predictions
marker = pd.read_csv(predictions / "combined_marker_predicted_and_nsti.tsv.gz", sep="\t").set_index("sequence")
ec = pd.read_csv(predictions / "bac_EC_predicted.tsv.gz", sep="\t", index_col=0)
retained = pd.read_csv(predictions / "EC_metagenome_out/seqtab_norm.tsv.gz", sep="\t", index_col=0)
weighted = pd.read_csv(predictions / "EC_metagenome_out/weighted_nsti.tsv.gz", sep="\t")
observed = pd.read_csv(predictions / "EC_metagenome_out/pred_metagenome_unstrat.tsv.gz", sep="\t", index_col=0)
assert set(marker.index) == set(counts.index)
assert set(retained.columns) == set(counts.columns)
enzymes = config["picrust2"]["enzymes"]
selected = config["picrust2"]["table_s2_asvs"]
table = ec.reindex(selected).reindex(columns=enzymes)
table["in_prediction_table"] = table.index.isin(ec.index)
table = table.join(marker[["metadata_NSTI", "16S_rRNA_Count"]])
taxonomy = pd.read_csv("data/taxonomy.tsv.gz", sep="\t", index_col=0)
table = table.join(taxonomy[["order", "family", "genus"]])
selection = pd.read_csv(work / "incubation_display_selection.tsv", sep="\t")
table["incubation_candidate"] = table.index.isin(selection.loc[(selection.BH < 0.05) & (selection.slope > 0), "ASV"])
table.index.name = "ASV"
table.to_csv(output / "tables/Table_S2_predicted_EC_FINAL.tsv", sep="\t")

# Verify the selected sample-level EC totals independently of the output summary.
normalized = counts.loc[retained.index].div(marker.loc[retained.index, "16S_rRNA_Count"], axis=0).round(2)
assert np.allclose(normalized, retained.loc[normalized.index, normalized.columns])
expected = ec.loc[retained.index, enzymes].T.dot(normalized)
assert np.allclose(expected, observed.loc[enzymes, expected.columns], rtol=1e-7, atol=0.011)
expected.to_csv(output / "tables/predicted_EC_sample_abundance.tsv", sep="\t")
excluded = counts.index.difference(retained.index)
qc = pd.DataFrame({"original_reads": counts.sum(), "retained_reads": counts.loc[counts.index.intersection(retained.index)].sum()})
qc["retained_fraction"] = qc.retained_reads / qc.original_reads
qc.to_csv(output / "diagnostics/function_sample_retention.tsv", sep="\t")
marker.to_csv(output / "diagnostics/function_NSTI.tsv", sep="\t")
weighted.to_csv(output / "diagnostics/function_weighted_NSTI.tsv", sep="\t", index=False)
report = {
    "prediction_source": str(predictions), "PICRUSt2_version": config["picrust2"]["version"],
    "input_ASVs": len(counts), "input_samples": len(counts.columns),
    "marker_placed_ASVs": len(marker), "EC_retained_ASVs": len(retained),
    "excluded_ASVs": list(excluded), "minimum_sample_read_retention": float(qc.retained_fraction.min()),
    "selected_EC_abundance_reconstruction_passed": True,
}
(output / "diagnostics/function_prediction_qc.json").write_text(json.dumps(report, indent=2) + "\n")
print(json.dumps(report, indent=2))
