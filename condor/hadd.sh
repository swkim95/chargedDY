#!/bin/bash

# hadd ROOT files per process and write output to a separate results/ directory.
#
# Usage:
#   ./hadd.sh <era_directory>
#   ./hadd.sh ../analysis/20260406_FakeRateStudy_3/fakeRate_loose/2018
#
# Input:  <base>/<era>/<process>/<process>_*.root
# Output: <base>/results/<era>/hist_<process>.root

if [ "$#" -ne 1 ]; then
    echo "Usage: $0 <era_directory>"
    echo "Example: $0 ../analysis/20260406_FakeRateStudy_3/fakeRate_loose/2018"
    exit 1
fi

INPUT_PATH="$1"
if [[ ! "$INPUT_PATH" = /* ]]; then
    INPUT_PATH="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
fi
INPUT_PATH="${INPUT_PATH%/}"

if [ ! -d "$INPUT_PATH" ]; then
    echo "Error: Directory '$INPUT_PATH' does not exist"
    exit 1
fi

ERA=$(basename "$INPUT_PATH")
PARENT=$(dirname "$INPUT_PATH")
OUTPUT_PATH="${PARENT}/results/${ERA}"

mkdir -p "$OUTPUT_PATH"

echo "Input:  $INPUT_PATH"
echo "Output: $OUTPUT_PATH"
echo ""

for process_dir in "$INPUT_PATH"/*/; do
    [ -d "$process_dir" ] || continue
    process_name=$(basename "$process_dir")
    echo "Merging files for: $process_name"
    hadd -f "$OUTPUT_PATH/hist_$process_name.root" "$process_dir"/*.root
done

echo ""
echo "Performing special merging for specific samples..."

merge_files() {
    local pattern="$1"
    local output="$2"
    if ls "$OUTPUT_PATH"/hist_"$pattern"_*.root 1> /dev/null 2>&1; then
        echo "Merging $pattern samples..."
        hadd -f "$OUTPUT_PATH/$output" "$OUTPUT_PATH"/hist_"$pattern"_*.root
    else
        echo "Warning: No files found matching pattern $pattern"
    fi
}

merge_files "DYJetsToMuMu_M-10to50" "hist_DYJetsToMuMu_M-10to50.root"
merge_files "WJetsToLNu_HT-100To200" "hist_WJetsToLNu_HT-100To200.root"
merge_files "WJetsToLNu_HT-200To400" "hist_WJetsToLNu_HT-200To400.root"
merge_files "WJetsToLNu_HT-400To600" "hist_WJetsToLNu_HT-400To600.root"
merge_files "WJetsToLNu_HT600To800" "hist_WJetsToLNu_HT600To800.root"
merge_files "WJetsToLNu_HT800To1200" "hist_WJetsToLNu_HT800To1200.root"
merge_files "WJetsToLNu_HT1200To2500" "hist_WJetsToLNu_HT1200To2500.root"
merge_files "WJetsToLNu_HT2500ToInf" "hist_WJetsToLNu_HT2500ToInf.root"
merge_files "WToMuNu_M-200" "hist_WToMuNu_M-200.root"

echo ""
echo "All merging operations completed. Output in $OUTPUT_PATH"

