#!/usr/bin/env bash
# Run from anywhere; tests/ must be inside the NDP checkout.
set -euo pipefail
TESTS="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$TESTS")"
ACTION="${1:---check}"
if [[ $# -gt 1 || ( "$ACTION" != --record && "$ACTION" != --check ) ]]; then
    echo 'Usage: bash tests/run_tests.sh [--record | --check]' >&2; exit 2
fi
for tool in nextflow python3 NanoFilt seqkit emu; do
    command -v "$tool" >/dev/null || { echo "Missing tool: $tool (activate NDP Conda environment)" >&2; exit 2; }
done
for file in main.nf nextflow.config; do
    [[ -f "$ROOT/$file" ]] || { echo "Missing $ROOT/$file" >&2; exit 2; }
done
for mode in 1bc 2bc; do
    compgen -G "$TESTS/data/$mode/*.fastq" >/dev/null || { echo "No FASTQ fixtures in tests/data/$mode" >&2; exit 2; }
done
mkdir -p "$TESTS/runs" "$TESTS/expected"
if [[ "$ACTION" == --record ]] && compgen -G "$TESTS/expected/*.json" >/dev/null; then
    echo 'Reference files already exist. Archive them explicitly before recording a new baseline.' >&2; exit 2
fi
CASES=(1bc 1bc-degenerate 2bc 2bc-degenerate custom-threshold skip-emu no-counts)
if [[ "$ACTION" == --check ]]; then
    for name in "${CASES[@]}"; do
        [[ -f "$TESTS/expected/$name.json" ]] || { echo "Missing reference: $name.json (run --record on the validated version first)" >&2; exit 2; }
    done
fi
RUN="$(mktemp -d "$TESTS/runs/run.XXXXXX")"
mkdir "$RUN/snapshots"
export NXF_DISABLE_CHECK_LATEST=true
passed=0
trap 'echo "FAIL: test suite stopped. Logs and outputs: $RUN" >&2' ERR

run_case() {
    local name="$1" mode="$2" threshold="$3" kind="$4"
    shift 4
    local family="${mode%%-*}" dir="$RUN/$name" reference="$RUN/snapshots/$name.json"
    local fixtures="$TESTS/data/$family"
    # Optional mode-specific fixture directory takes priority.
    if compgen -G "$TESTS/data/$mode/*.fastq" >/dev/null; then fixtures="$TESTS/data/$mode"; fi
    mkdir "$dir"
    echo "Running $name ..."
    (
        cd "$dir"
        nextflow -log nextflow.log run "$ROOT/main.nf" -c "$ROOT/nextflow.config" -ansi-log false \
            -work-dir "$dir/work" -with-trace "$dir/trace.tsv" \
            --reads "$fixtures/*.fastq" --mode "$mode" --outdir "$dir/results" \
            --threads 4 "$@" > console.log 2>&1
    )
    if [[ "$ACTION" == --check ]]; then reference="$TESTS/expected/$name.json"; fi
    local validation_args=()
    if [[ "$name" == custom-threshold ]]; then validation_args+=(--require-threshold-table); fi
    python3 "$TESTS/validate_results.py" "$dir/results" "$fixtures" "$reference" "$ACTION" \
        --threshold "$threshold" --kind "$kind" --trace "$dir/trace.tsv" ${validation_args[@]+"${validation_args[@]}"}
    echo "PASS $name"
    passed=$((passed+1))
}

run_case 1bc 1bc 0.01 full
run_case 1bc-degenerate 1bc-degenerate 0.01 full
run_case 2bc 2bc 0.01 full
run_case 2bc-degenerate 2bc-degenerate 0.01 full
run_case custom-threshold 2bc 0.005 full --min_abundance 0.005
run_case skip-emu 2bc 0.01 skip --skip_emu true
run_case no-counts 2bc 0.01 no-counts --keep_counts false

# Resume the original 2bc session from its original launch/work directory.
echo 'Running resume ...'
dir="$RUN/2bc"
(
    cd "$dir"
    nextflow -log resume.log run "$ROOT/main.nf" -c "$ROOT/nextflow.config" -ansi-log false \
        -work-dir "$dir/work" -with-trace "$dir/resume-trace.tsv" -resume \
        --reads "$TESTS/data/2bc/*.fastq" --mode 2bc --outdir "$dir/results" \
        --threads 4 > resume-console.log 2>&1
)
reference="$TESTS/expected/2bc.json"
[[ "$ACTION" == --check ]] || reference="$RUN/snapshots/2bc.json"
python3 "$TESTS/validate_results.py" "$dir/results" "$TESTS/data/2bc" "$reference" --check \
    --threshold 0.01 --kind full --trace "$dir/resume-trace.tsv" --cached
passed=$((passed+1)); echo 'PASS resume'

# Negative tests require a nonzero exit AND a relevant diagnostic.
negative() {
    local name="$1" pattern="$2" dir="$RUN/$1"
    shift 2
    mkdir "$dir"
    if ( cd "$dir"; nextflow -log nextflow.log run "$ROOT/main.nf" -c "$ROOT/nextflow.config" -ansi-log false "$@" > console.log 2>&1 ); then
        echo "FAIL $name: unexpectedly succeeded" >&2; return 1
    fi
    if ! grep -Eiq -- "$pattern" "$dir/console.log" "$dir/nextflow.log"; then
        echo "FAIL $name: expected error message not found" >&2; return 1
    fi
    passed=$((passed+1)); echo "PASS $name"
}
negative missing-reads 'Missing --reads' --mode 2bc
negative invalid-mode 'Invalid or missing --mode' --reads "$TESTS/data/2bc/*.fastq" --mode invalid
negative invalid-threads 'threads must be at least 1' --reads "$TESTS/data/2bc/*.fastq" --mode 2bc --threads 0
negative missing-input 'No files match|does not exist|No such file|Cannot find|not found' --reads "$RUN/nonexistent/*.fastq" --mode 2bc --skip_emu true

if [[ "$ACTION" == --record ]]; then
    cp "$RUN/snapshots/"*.json "$TESTS/expected/"
    echo 'Reference snapshots recorded. Review and commit tests/expected/. '
fi
printf '\n%s/12 tests passed.\nLogs and outputs: %s\n' "$passed" "$RUN"
