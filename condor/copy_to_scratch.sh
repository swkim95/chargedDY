#!/bin/bash

# Copy ROOT result files to scratch space before hadding.
# Uses rsync to skip already-copied files on re-runs.
# Skips log_condor/, condor submit files, and shell scripts — only *.root files are transferred.
#
# Usage:
#   ./copy_to_scratch.sh <result_directory> [--dry-run]
#   ./copy_to_scratch.sh ../analysis/20260406_FakeRateStudy_3/fakeRate_loose
#   ./copy_to_scratch.sh /full/path/to/analysis/20260406_FakeRateStudy_3/fakeRate_loose --dry-run

SCRATCH_BASE="/u/user/swkim/SE_UserHome/CMS_chargedDY_results/results_highpT/test_codeUpdate_20260101"

DRY_RUN=""
POSITIONAL=()
for arg in "$@"; do
    case $arg in
        --dry-run) DRY_RUN="--dry-run" ;;
        *) POSITIONAL+=("$arg") ;;
    esac
done

if [ "${#POSITIONAL[@]}" -ne 1 ]; then
    echo "Usage: $0 <result_directory> [--dry-run]"
    echo "Example: $0 ../analysis/20260406_FakeRateStudy_3/fakeRate_loose"
    exit 1
fi

INPUT_PATH="${POSITIONAL[0]}"
if [[ ! "$INPUT_PATH" = /* ]]; then
    INPUT_PATH="$(cd "$INPUT_PATH" 2>/dev/null && pwd)"
    if [ $? -ne 0 ]; then
        echo "Error: Cannot resolve path '${POSITIONAL[0]}'"
        exit 1
    fi
fi
INPUT_PATH="${INPUT_PATH%/}"

if [ ! -d "$INPUT_PATH" ]; then
    echo "Error: Directory '$INPUT_PATH' does not exist"
    exit 1
fi

REL_PATH="${INPUT_PATH#*analysis/}"
if [ "$REL_PATH" = "$INPUT_PATH" ]; then
    echo "Error: Could not find 'analysis/' in the path '$INPUT_PATH'"
    echo "The input directory must be under an 'analysis/' directory."
    exit 1
fi

DEST_BASE="${SCRATCH_BASE}/${REL_PATH}"

echo "Source:      $INPUT_PATH"
echo "Destination: $DEST_BASE"
[ -n "$DRY_RUN" ] && echo "Mode:        DRY RUN (no files will be copied)"
echo ""

mkdir -p "$DEST_BASE"

# rsync the entire tree in one shot:
#   --include/--exclude rules keep only *.root files and the era/process directory structure
#   --prune-empty-dirs avoids creating directories with no .root files
rsync -av --progress $DRY_RUN \
    --include='*/' \
    --include='*.root' \
    --exclude='*' \
    --prune-empty-dirs \
    "$INPUT_PATH/" "$DEST_BASE/"

echo ""
if [ -n "$DRY_RUN" ]; then
    echo "Dry run complete. Re-run without --dry-run to actually copy."
else
    echo "Done. ROOT files synced to $DEST_BASE"
fi
