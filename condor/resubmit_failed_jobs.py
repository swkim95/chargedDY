#!/usr/bin/env python3
"""
Resubmit failed HTCondor jobs based on check_condor_logs.py output.

Usage:
    python3 resubmit_failed_jobs.py <log_file> [--submit]

Examples:
    # Create resubmit files for inspection (default, does NOT submit)
    python3 resubmit_failed_jobs.py ../analysis/20260212_Result/noCorrection_log.txt

    # Create resubmit files AND submit them
    python3 resubmit_failed_jobs.py ../analysis/20260212_Result/noCorrection_log.txt --submit

The script reads the log file produced by check_condor_logs.py, identifies
failed jobs from lines like:
    /path/to/.../log_condor/log/l_3.log || exit-code: 139

For each failed job it:
  1. Extracts the process directory and process ID from the log path
  2. Reads the original .sub file to find the filelist
  3. Looks up the correct input file for that process ID
  4. Groups failed jobs by process directory
  5. Creates a resubmit .sub + args file per process directory
  6. Optionally submits them via condor_submit
"""

import argparse
import os
import re
import sys
from collections import defaultdict


def parse_failed_jobs(log_file):
    """
    Parse the log file and extract failed job info.
    Each failed line looks like:
        /path/to/.../log_condor/log/l_3.log || exit-code: 139

    The log file from check_condor_logs.py lists failed jobs at the top,
    then repeats them in the "SUMMARY PER ERA" section. We stop parsing
    at the first separator line ("====...") to avoid duplicates.

    Returns list of (log_path, reason) tuples.
    """
    failed_jobs = []
    seen = set()
    # Match lines: <path>/log_condor/log/l_<N>.log || <reason>
    pattern = re.compile(r'^(/\S+/log_condor/log/l_\d+\.log)\s*\|\|\s*(.+)$')
    separator = re.compile(r'^={10,}$')

    with open(log_file, 'r') as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            # Stop at the summary section to avoid double-counting
            if separator.match(line):
                break
            m = pattern.match(line)
            if m:
                log_path = m.group(1)
                if log_path not in seen:
                    seen.add(log_path)
                    failed_jobs.append((log_path, m.group(2).strip()))

    return failed_jobs


def extract_job_info(log_path):
    """
    From a log path like:
        /path/to/analysis/<config>/<era>/<process>/log_condor/log/l_3.log
    Extract:
        - process_dir: /path/to/analysis/<config>/<era>/<process>/
        - process_name: <process>
        - process_id: 3
    """
    # Extract process ID from l_N.log
    basename = os.path.basename(log_path)
    m = re.match(r'l_(\d+)\.log', basename)
    if not m:
        return None
    process_id = int(m.group(1))

    # process_dir is 3 levels up from the log file
    # log_path: .../process_name/log_condor/log/l_N.log
    process_dir = os.path.dirname(os.path.dirname(os.path.dirname(log_path)))
    process_name = os.path.basename(process_dir)

    return process_dir, process_name, process_id


def get_filelist_from_sub(sub_file):
    """
    Read the .sub file and extract the filelist path from the
    'queue InputFileList from <path>' line.
    """
    pattern = re.compile(r'^\s*queue\s+\w+\s+from\s+(.+)$', re.IGNORECASE)
    with open(sub_file, 'r') as f:
        for line in f:
            m = pattern.match(line.strip())
            if m:
                return m.group(1).strip()
    return None


def get_input_file_by_id(filelist_path, process_id):
    """
    Get the input file corresponding to process_id (0-indexed line number).
    """
    with open(filelist_path, 'r') as f:
        lines = [l.strip() for l in f if l.strip()]
    if process_id < len(lines):
        return lines[process_id]
    return None


def get_request_memory_from_sub(sub_file):
    """
    Extract request_memory from the .sub file.
    """
    pattern = re.compile(r'^\s*request_memory\s*=\s*(.+)$', re.IGNORECASE)
    with open(sub_file, 'r') as f:
        for line in f:
            m = pattern.match(line.strip())
            if m:
                return m.group(1).strip()
    return "1024 MB"


def get_job_batch_name_from_sub(sub_file):
    """
    Extract JobBatchName from the .sub file.
    """
    pattern = re.compile(r'^\s*JobBatchName\s*=\s*(.+)$', re.IGNORECASE)
    with open(sub_file, 'r') as f:
        for line in f:
            m = pattern.match(line.strip())
            if m:
                return m.group(1).strip()
    return None


def create_resubmit_files(process_dir, process_name, failed_entries, request_memory, job_batch_name):
    """
    Create resubmit .sub and args files for a set of failed jobs
    in a single process directory.

    failed_entries: list of (process_id, input_file) tuples
    """
    args_file = os.path.join(process_dir, f"resubmit_{process_name}_args.txt")
    sub_file = os.path.join(process_dir, f"resubmit_{process_name}.sub")

    # Write args file: each line is "input_file, process_id"
    with open(args_file, 'w') as f:
        for proc_id, input_file in sorted(failed_entries):
            f.write(f"{input_file}, {proc_id}\n")

    # Write .sub file
    exe_script = f"exe_{process_name}.sh"
    batch_name_line = f"\nJobBatchName = resubmit_{job_batch_name}" if job_batch_name else ""
    sub_content = f"""universe = vanilla
executable = {exe_script}

arguments = $(InputFile) $(OrigProcess)
request_memory = {request_memory}

should_transfer_files = YES
when_to_transfer_output = ON_EXIT

output = ./log_condor/out/o_$(OrigProcess).out
error  = ./log_condor/err/e_$(OrigProcess).err
log    = ./log_condor/log/l_$(OrigProcess).log
{batch_name_line}
queue InputFile, OrigProcess from {os.path.basename(args_file)}
"""
    with open(sub_file, 'w') as f:
        f.write(sub_content)

    return sub_file, args_file


def main():
    parser = argparse.ArgumentParser(
        description="Resubmit failed HTCondor jobs from check_condor_logs.py output"
    )
    parser.add_argument("log_file", help="Path to the log summary file (e.g. noCorrection_log.txt)")
    parser.add_argument("--submit", action="store_true",
                        help="Create resubmit files AND submit via condor_submit")
    args = parser.parse_args()

    # 1. Parse failed jobs from the log file
    failed_jobs = parse_failed_jobs(args.log_file)
    if not failed_jobs:
        print("No failed jobs found in the log file.")
        sys.exit(0)

    print(f"Found {len(failed_jobs)} failed job(s) in {args.log_file}")

    # 2. Group by process directory
    grouped = defaultdict(list)  # process_dir -> [(process_id, reason)]
    for log_path, reason in failed_jobs:
        info = extract_job_info(log_path)
        if info is None:
            print(f"  [WARNING] Could not parse: {log_path}")
            continue
        process_dir, process_name, process_id = info
        grouped[process_dir].append((process_name, process_id, reason))

    # 3. For each process directory, resolve input files and create resubmit files
    submit_commands = []
    total_resubmit = 0

    for process_dir, entries in sorted(grouped.items()):
        process_name = entries[0][0]
        sub_file = os.path.join(process_dir, f"condor_{process_name}.sub")

        if not os.path.exists(sub_file):
            print(f"  [WARNING] Sub file not found: {sub_file}")
            continue

        # Get filelist path from original .sub
        filelist_path = get_filelist_from_sub(sub_file)
        if not filelist_path or not os.path.exists(filelist_path):
            print(f"  [WARNING] Filelist not found: {filelist_path} (from {sub_file})")
            continue

        # Get request_memory and JobBatchName from original .sub
        request_memory = get_request_memory_from_sub(sub_file)
        job_batch_name = get_job_batch_name_from_sub(sub_file)

        # Resolve input files for each failed process ID
        failed_entries = []
        for _, process_id, reason in entries:
            input_file = get_input_file_by_id(filelist_path, process_id)
            if input_file is None:
                print(f"  [WARNING] Process ID {process_id} out of range in {filelist_path}")
                continue
            failed_entries.append((process_id, input_file))

        if not failed_entries:
            continue

        total_resubmit += len(failed_entries)

        print(f"\n  [{process_name}] {len(failed_entries)} failed job(s)")
        for proc_id, input_file in sorted(failed_entries):
            print(f"    Process {proc_id}: {os.path.basename(input_file)}")

        # Always create resubmit files so user can inspect them
        resub_sub, resub_args = create_resubmit_files(
            process_dir, process_name, failed_entries, request_memory, job_batch_name
        )
        print(f"    -> Created: {os.path.basename(resub_sub)}")
        print(f"       Args:    {os.path.basename(resub_args)}")
        submit_commands.append((process_dir, resub_sub, len(failed_entries)))

    print(f"\n{'='*60}")
    print(f"Total: {total_resubmit} jobs to resubmit across {len(submit_commands)} process directories")
    print(f"{'='*60}")

    if not submit_commands:
        print("Nothing to submit.")
        sys.exit(0)

    if not args.submit:
        print("\nResubmit files created. Please inspect them, then re-run with --submit.")
        print("\nOr submit manually:")
        for process_dir, resub_sub, count in submit_commands:
            print(f"  cd {process_dir} && condor_submit {os.path.basename(resub_sub)}")
        sys.exit(0)

    # 4. Submit
    print("\nSubmitting jobs...")
    success = 0
    fail = 0
    for process_dir, resub_sub, count in submit_commands:
        resub_basename = os.path.basename(resub_sub)
        ret = os.system(f"cd {process_dir} && condor_submit {resub_basename}")
        if ret == 0:
            print(f"  [OK] {resub_basename} ({count} jobs) in {process_dir}")
            success += count
        else:
            print(f"  [FAIL] condor_submit failed for {resub_sub}")
            fail += count

    print(f"\nDone: {success} submitted, {fail} failed to submit")


if __name__ == '__main__':
    main()
