#!/bin/bash
#
# Resubmit the two data jobs affected by the MET significance veto bug.
#   - 2018 SingleMuon_Run2018D  Process 4  (filelist _3.txt)
#   - 2017 SingleMuon_Run2017F  Process 5  (filelist _5.txt)
#
# Usage:
#   ./resubmit_met_significance_fix.sh <base_dir> [--submit]
#
# Example:
#   ./resubmit_met_significance_fix.sh ../analysis/20260222_Jet_related_configs_Rerun2016s/noBveto
#   ./resubmit_met_significance_fix.sh ../analysis/20260222_Jet_related_configs_Rerun2016s/noBveto --submit

if [ "$#" -lt 1 ]; then
    echo "Usage: $0 <base_dir> [--submit]"
    echo "  base_dir : path to the noBveto output directory (contains 2017/, 2018/ subdirs)"
    echo "  --submit : actually submit the jobs (default: only create resubmit files)"
    exit 1
fi

BASE_DIR="$1"
DO_SUBMIT=false
if [ "$2" = "--submit" ]; then
    DO_SUBMIT=true
fi

if [[ ! "$BASE_DIR" = /* ]]; then
    BASE_DIR="$(cd "$BASE_DIR" && pwd)"
fi

BASE_TAG="$(basename "$BASE_DIR")"

FILELIST_BASE="/u/user/swkim/CMS/chargedDY_NanoAOD/highPt/test_codeUpdate_20260101/chargedDY/fileList"

declare -A JOBS
JOBS["2018/SingleMuon_Run2018D"]="4"
JOBS["2017/SingleMuon_Run2017F"]="5"

declare -A FILELISTS
FILELISTS["2018/SingleMuon_Run2018D"]="${FILELIST_BASE}/2018/SingleMuon_Run2018D.txt"
FILELISTS["2017/SingleMuon_Run2017F"]="${FILELIST_BASE}/2017/SingleMuon_Run2017F.txt"

echo "========================================"
echo " MET significance fix: resubmit 2 jobs"
echo "========================================"
echo "Base directory: ${BASE_DIR}"
echo ""

for key in "${!JOBS[@]}"; do
    PROC_ID="${JOBS[$key]}"
    PROCESS_NAME=$(basename "$key")
    PROCESS_DIR="${BASE_DIR}/${key}"
    FILELIST="${FILELISTS[$key]}"

    if [ ! -d "$PROCESS_DIR" ]; then
        echo "[ERROR] Process directory not found: ${PROCESS_DIR}"
        continue
    fi
    if [ ! -f "$FILELIST" ]; then
        echo "[ERROR] Filelist not found: ${FILELIST}"
        continue
    fi

    INPUT_FILE=$(sed -n "$((PROC_ID + 1))p" "$FILELIST")
    if [ -z "$INPUT_FILE" ]; then
        echo "[ERROR] Could not resolve Process ${PROC_ID} from ${FILELIST}"
        continue
    fi

    echo "[${PROCESS_NAME}] Process ${PROC_ID} -> $(basename "$INPUT_FILE")"

    ARGS_FILE="${PROCESS_DIR}/resubmit_${PROCESS_NAME}_args.txt"
    SUB_FILE="${PROCESS_DIR}/resubmit_${PROCESS_NAME}.sub"

    echo "${INPUT_FILE}, ${PROC_ID}" > "$ARGS_FILE"

    cat > "$SUB_FILE" <<SUBEOF
universe = vanilla
executable = exe_${PROCESS_NAME}.sh

arguments = \$(InputFile) \$(OrigProcess)
request_memory = 512 MB

should_transfer_files = YES
when_to_transfer_output = ON_EXIT

output = ./log_condor/out/o_\$(OrigProcess).out
error  = ./log_condor/err/e_\$(OrigProcess).err
log    = ./log_condor/log/l_\$(OrigProcess).log

JobBatchName = resubmit_${BASE_TAG}_${PROCESS_NAME}_METfix
queue InputFile, OrigProcess from $(basename "$ARGS_FILE")
SUBEOF

    echo "  -> Created: $(basename "$SUB_FILE")"
    echo "  -> Args:    $(basename "$ARGS_FILE")"

    if $DO_SUBMIT; then
        echo "  -> Submitting..."
        cd "$PROCESS_DIR" && condor_submit "$(basename "$SUB_FILE")"
        cd - > /dev/null
    fi
    echo ""
done

echo "========================================"
if $DO_SUBMIT; then
    echo "Jobs submitted."
else
    echo "Resubmit files created. Inspect them, then re-run with --submit."
    echo ""
    echo "Or submit manually:"
    for key in "${!JOBS[@]}"; do
        PROCESS_NAME=$(basename "$key")
        echo "  cd ${BASE_DIR}/${key} && condor_submit resubmit_${PROCESS_NAME}.sub"
    done
fi
echo "========================================"
