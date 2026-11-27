#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
PYTHON="${PYTHON:-python}"

DEFAULT_REFERENCE_DIR="/mnt/data/BioAI_ONT_Assignment/independent_holdout_20261126/references"
REFERENCE_SOURCE="${ONT_REFERENCE_DIR:-$DEFAULT_REFERENCE_DIR}"

WRAPPER="$ROOT/reproducibility/source/simulate_dataset_parallel.py"
SERIAL="$ROOT/reproducibility/source/simulation/simulate_dataset.py"
EXPECTED="$ROOT/submission/ground_truth.tsv"

die() {
    echo "ERROR: $*" >&2
    exit 1
}

echo "Project: $ROOT"
echo "Reference source: $REFERENCE_SOURCE"

test -s "$WRAPPER" || die "Parallel simulator is missing."
test -s "$SERIAL" || die "Underlying simulator is missing."
test -s "$EXPECTED" || die "Submitted ground_truth.tsv is missing."

grep -qx 'SEED = 20261126' "$SERIAL" \
    || die "The underlying simulator does not contain the expected fixed seed."

command -v badread >/dev/null || die "Badread is not on PATH; activate bioai_ont."
command -v samtools >/dev/null || die "samtools is not on PATH."

badread --version 2>&1 | grep -q '0.4.2' \
    || die "This submission was validated with Badread 0.4.2."
samtools --version 2>&1 | head -1 | grep -q 'samtools 1.25' \
    || die "This submission was validated with samtools 1.25."

"$PYTHON" -c 'import Bio' \
    || die "Biopython is unavailable in the active Python environment."

# Reference inputs: link local files into the repository layout.
declare -a REQUIRED=(
  "human/Homo_sapiens_GRCh38.p14_primary_chromosomes.fna"
  "bacteria/Klebsiella_pneumoniae_MGH78578_NC_009648.1.fna"
  "bacteria/Pseudomonas_aeruginosa_PAO1_NC_002516.2.fna"
  "bacteria/Staphylococcus_aureus_USA300_FPR3757_NC_007793.1.fna"
  "bacteria/Staphylococcus_epidermidis_ATCC12228_NC_004461.1.fna"
  "bacteria/Methylorubrum_extorquens_AM1_NC_012808.1.fna"
)

for rel in "${REQUIRED[@]}"; do
    target="$ROOT/reproducibility/source/references/$rel"
    source="$REFERENCE_SOURCE/$rel"

    mkdir -p "$(dirname "$target")"

    if [ ! -s "$target" ]; then
        [ -s "$source" ] || die "Required reference not found: $source"
        ln -s "$source" "$target"
    fi

    [ -s "$target" ] || die "Reference is missing or empty: $target"
done

echo "All six reference inputs are available."

# Read the output-directory option from the wrapper's own argparse
# definition rather than assuming its command-line spelling.
OUTPUT_FLAG="$("$PYTHON" - "$WRAPPER" <<'PY'
import ast
import sys

tree = ast.parse(open(sys.argv[1], encoding="utf-8").read())

for node in ast.walk(tree):
    if not isinstance(node, ast.Call):
        continue
    if not isinstance(node.func, ast.Attribute):
        continue
    if node.func.attr != "add_argument":
        continue

    options = [
        arg.value for arg in node.args
        if isinstance(arg, ast.Constant)
        and isinstance(arg.value, str)
        and arg.value.startswith("--")
    ]

    help_node = next(
        (kw.value for kw in node.keywords if kw.arg == "help"),
        None
    )
    help_text = "".join(
        x.value for x in ast.walk(help_node)
        if isinstance(x, ast.Constant) and isinstance(x.value, str)
    ) if help_node is not None else ""

    if options and "output directory" in help_text.lower():
        print(options[0])
        break
else:
    raise SystemExit("Could not identify the wrapper output-directory option.")
PY
)" || die "Could not identify the output directory argument."

# Each run receives a new output directory. Existing validated data
# are never overwritten.
OUT_REL="generated_$(date +%Y%m%d_%H%M%S)"
OUT_ROOT="$ROOT/reproducibility/source/$OUT_REL"

echo
echo "========== REGENERATION SETTINGS =========="
echo "Fixed seed: 20261126"
echo "Badread workers: 4"
echo "Output: $OUT_REL"
echo "Maximum allowed runtime: 600 seconds"

START="$(date +%s)"

timeout 600s "$PYTHON" "$WRAPPER" \
    --workers 4 \
    "$OUTPUT_FLAG" "$OUT_REL"

ELAPSED=$(( $(date +%s) - START ))

GENERATED="$OUT_ROOT/ground_truth/ground_truth.tsv"

if [ ! -s "$GENERATED" ]; then
    GENERATED="$(find "$OUT_ROOT" -type f -name ground_truth.tsv -print -quit)"
fi

[ -n "$GENERATED" ] && [ -s "$GENERATED" ] \
    || die "Simulation finished but generated ground_truth.tsv was not found."

echo
echo "========== BYTE-FOR-BYTE GROUND-TRUTH COMPARISON =========="

cmp "$EXPECTED" "$GENERATED" \
    || die "Regenerated ground truth differs from submission/ground_truth.tsv."

ROWS="$("$PYTHON" - "$GENERATED" <<'PY'
import csv
import sys

with open(sys.argv[1], newline="", encoding="utf-8") as f:
    print(sum(1 for _ in csv.DictReader(f, delimiter="\t")))
PY
)"

[ "$ROWS" -eq 42 ] || die "Expected 42 ground-truth data rows; found $ROWS."

cat > "$OUT_ROOT/REGENERATION_VERIFICATION.txt" <<REPORT
Fixed seed: 20261126
Badread workers: 4
Ground-truth data rows: $ROWS
Elapsed wall-clock seconds: $ELAPSED
Submitted ground truth: $EXPECTED
Regenerated ground truth: $GENERATED
Byte-for-byte comparison: PASS
REPORT

echo "Ground truth: IDENTICAL"
echo "Ground-truth rows: $ROWS"
echo "Elapsed seconds: $ELAPSED"
echo "Reproduction output: $OUT_ROOT"
