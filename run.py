#!/usr/bin/env python3
"""Reproduce the publication's ASV analyses, tables and figure PDFs."""
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
os.chdir(ROOT)
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("stage", nargs="?", default="all", choices=["all", "analysis", "figures", "check"])
parser.add_argument("--output", type=Path, default=Path("output"))
parser.add_argument("--rscript", default="Rscript", help="Rscript executable in the analysis environment")
parser.add_argument("--predict", action="store_true", help="Recompute PICRUSt2 predictions instead of using the included verified predictions")
parser.add_argument("--picrust2", help="Optional path to picrust2_pipeline.py in its own environment")
parser.add_argument("--picrust2-env", default="acetaldehyde-picrust2", help="Conda environment used when --picrust2 is omitted")
args = parser.parse_args()
if args.predict and args.stage not in ("all", "analysis"):
    parser.error("--predict requires the all or analysis stage")
output = args.output.resolve()
output.mkdir(parents=True, exist_ok=True)
logs = output / "diagnostics"
logs.mkdir(exist_ok=True)
env = os.environ.copy()
env.update(ACETALDEHYDE_OUTPUT=str(output), OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", TZ="UTC")


def execute(command, name, environment=env):
    print("Running", name, flush=True)
    with (logs / f"{name}.log").open("w") as log:
        process = subprocess.Popen(command, env=environment, stdout=subprocess.PIPE,
                                   stderr=subprocess.STDOUT, text=True)
        for line in process.stdout:
            print(line, end="", flush=True)
            log.write(line)
        if process.wait():
            raise SystemExit(f"{name} failed; see {logs / (name + '.log')}")


inputs = json.loads(Path("data/checksums.json").read_text())
for name, expected in inputs.items():
    actual = hashlib.sha256(Path(name).read_bytes()).hexdigest()
    if actual != expected:
        raise SystemExit(f"Input differs from the publication dataset: {name}")
fingerprint = hashlib.sha256((Path("config.json").read_text() + json.dumps(inputs, sort_keys=True)).encode()).hexdigest()

# Check optional runtime dependencies before starting the expensive models.
if args.stage in ("all", "analysis"):
    for package in ("numpy", "pandas"):
        if importlib.util.find_spec(package) is None:
            raise SystemExit(f"Missing Python dependency: {package}. Activate the analysis environment.")
if args.stage in ("all", "figures"):
    for program in ("pdftocairo", "inkscape", "fc-match"):
        if not shutil.which(program):
            raise SystemExit(f"Missing figure dependency: {program}")
    for font in ("Arial", "Times New Roman"):
        match = subprocess.check_output(["fc-match", "-f", "%{family}", font], text=True)
        if font.lower() not in match.lower():
            raise SystemExit(f"Install {font} before plotting to preserve the publication's figure style.")

if args.stage in ("all", "analysis"):
    (logs / "input_fingerprint.txt").unlink(missing_ok=True)
    if not shutil.which(args.rscript):
        raise SystemExit("Rscript not found. Activate the analysis environment or use --rscript.")
    for script in ["01_prepare_data.R", "02_community.R", "03_incubation.R", "04_uptake_associations.R"]:
        execute([args.rscript, "--vanilla", f"scripts/{script}"], Path(script).stem)
    predictions = Path("data/predictions")
    if args.predict:
        execute([sys.executable, "scripts/05_functional_predictions.py", "--prepare-only"], "05_prepare_predictions")
        predictions = output / "predictions"
        if predictions.exists():
            raise SystemExit("Prediction directory already exists; choose a new --output directory for --predict.")
        settings = json.loads(Path("config.json").read_text())["picrust2"]
        prediction_env = env.copy()
        if args.picrust2:
            executable = Path(args.picrust2).resolve()
            command = [str(executable)]
            prediction_env["PATH"] = str(executable.parent) + os.pathsep + env["PATH"]
        else:
            command = ["conda", "run", "--no-capture-output", "-n", args.picrust2_env, "picrust2_pipeline.py"]
        version = subprocess.check_output(command + ["--version"], env=prediction_env, text=True).strip()
        if version != "PICRUSt2 " + settings["version"]:
            raise SystemExit(f"Expected PICRUSt2 {settings['version']}; found {version}")
        (logs / "picrust2_version.txt").write_text(version + "\n")
        command += ["-s", str(output / "intermediate/picrust_input.fasta"),
                    "-i", str(output / "intermediate/picrust_input.tsv"), "-o", str(predictions),
                    "-p", str(settings["threads"]), "--stratified", "--per_sequence_contrib",
                    "--in_traits", "EC", "--no_pathways",
                    "--max_nsti", str(settings["max_nsti"]), "--min_align", str(settings["min_align"]), "--verbose"]
        execute(command, "05_picrust2", prediction_env)
    execute([sys.executable, "scripts/05_functional_predictions.py", "--predictions", str(predictions)], "05_functional_predictions")
    (logs / "input_fingerprint.txt").write_text(fingerprint + "\n")

if args.stage in ("all", "figures", "check"):
    if not (logs / "input_fingerprint.txt").exists() or (logs / "input_fingerprint.txt").read_text().strip() != fingerprint:
        raise SystemExit("Run the analysis stage for these inputs/settings before plotting or checking.")
if args.stage in ("all", "figures"):
    execute([args.rscript, "--vanilla", "scripts/06_figures.R"], "06_figures")
    execute([sys.executable, "scripts/07_export.py"], "07_export")
if args.stage in ("all", "figures", "check"):
    execute([sys.executable, "scripts/08_validate.py"], "08_validate")
print(f"Completed {args.stage}: {output}")
