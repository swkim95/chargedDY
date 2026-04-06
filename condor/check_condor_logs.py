#!/usr/bin/env python3
import argparse, glob, os, re, sys, json
from collections import defaultdict

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_FILELIST_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, '..', 'fileList'))
DEFAULT_EXPECTED_JSON = os.path.join(SCRIPT_DIR, 'expected_jobs.json')

class TeeWriter:
    """Write to both stdout and a file simultaneously."""
    def __init__(self, filepath):
        self._stdout = sys.stdout
        self._file = open(filepath, 'w')

    def write(self, data):
        self._stdout.write(data)
        self._file.write(data)

    def flush(self):
        self._stdout.flush()
        self._file.flush()

    def close(self):
        self._file.close()

def derive_log_path(base_dir: str) -> str:
    """Derive the output log file path from base_dir.

    For base_dir = '.../20260314_ABCD_impactParameters/region_CD_sip3d/'
    returns       '.../20260314_ABCD_impactParameters/region_CD_sip3d_log.txt'
    """
    abs_base = os.path.abspath(base_dir)
    # Strip trailing slashes so basename works correctly
    abs_base = abs_base.rstrip(os.sep)
    dirname = os.path.basename(abs_base)
    parent = os.path.dirname(abs_base)
    return os.path.join(parent, f'{dirname}_log.txt')

EXIT_CODE_RE = re.compile(r'(?i)exit-code\s+(\d+)')
RETURN_VAL_RE = re.compile(r'(?i)Normal termination\s*\(return value\s+(\d+)\)')
ABNORMAL_RE = re.compile(r'(?i)Abnormal termination(?:\s*\(signal\s+(\d+)\))?')

def parse_exit_status(text: str):
    # Find ALL occurrences of exit-code and pick the last one
    all_matches = list(EXIT_CODE_RE.finditer(text))
    if all_matches:
        code = int(all_matches[-1].group(1))
        return ('ok' if code == 0 else 'fail', code, None)
    
    # Fallback to return value
    all_return_matches = list(RETURN_VAL_RE.finditer(text))
    if all_return_matches:
        code = int(all_return_matches[-1].group(1))
        return ('ok' if code == 0 else 'fail', code, None)
    
    # Check for abnormal termination
    m = ABNORMAL_RE.search(text)
    if m:
        sig = m.group(1)
        return ('fail', None, ('signal', int(sig)) if sig else ('abnormal', None))
    
    return ('unknown', None, None)

def count_jobs_in_filelist(filelist_path: str) -> int:
    count = 0
    try:
        with open(filelist_path, 'r', errors='ignore') as f:
            for line in f:
                s = line.strip()
                if not s or s.startswith('#'):
                    continue
                count += 1
    except Exception:
        return 0
    return count

def scan_filelists_to_expected(filelist_root: str, eras):
    expected = {}
    target_eras = eras if eras else [d for d in os.listdir(filelist_root) if os.path.isdir(os.path.join(filelist_root, d))]
    for era in target_eras:
        era_dir = os.path.join(filelist_root, era)
        if not os.path.isdir(era_dir):
            continue
        subproc_to_count = {}
        for entry in os.listdir(era_dir):
            if not entry.endswith('.txt'):
                continue
            subproc = entry[:-4]
            filelist_path = os.path.join(era_dir, entry)
            subproc_to_count[subproc] = count_jobs_in_filelist(filelist_path)
        if subproc_to_count:
            expected[era] = subproc_to_count
    return expected

def save_expected_jobs_json(expected: dict, path: str) -> None:
    try:
        with open(path, 'w') as f:
            json.dump(expected, f, indent=2, sort_keys=True)
    except Exception:
        pass

def load_expected_jobs_json(path: str):
    try:
        with open(path, 'r') as f:
            return json.load(f)
    except Exception:
        return None

def extract_subprocess_from_path(path: str, base_dir: str, era: str, known_subprocesses):
    rel_path = os.path.relpath(path, base_dir)
    parts = rel_path.split(os.sep)
    idx = None
    for i, part in enumerate(parts):
        if part == era:
            idx = i
            break
    search_parts = parts[(idx + 1) if idx is not None else 0:]
    for part in search_parts:
        if part in known_subprocesses:
            return part
    if idx is not None and (idx + 1) < len(parts):
        return parts[idx + 1]
    return 'unknown-subproc'

def extract_era_from_path(path: str, base_dir: str):
    """Extract the era name from the path (e.g., 2016APV, 2016, 2017, 2018)"""
    rel_path = os.path.relpath(path, base_dir)
    parts = rel_path.split(os.sep)
    # Look for era-like patterns (year with optional suffix)
    for part in parts:
        if re.match(r'^\d{4}[A-Za-z]*$', part):
            return part
    return 'unknown'

def iter_logs(base_dir: str, pattern: str, eras):
    if eras:
        for era in eras:
            glob_pat = os.path.join(base_dir, '**', era, '**', pattern)
            for p in glob.iglob(glob_pat, recursive=True):
                yield (os.path.abspath(p), era)
    else:
        glob_pat = os.path.join(base_dir, '**', pattern)
        for p in glob.iglob(glob_pat, recursive=True):
            abs_p = os.path.abspath(p)
            era = extract_era_from_path(abs_p, base_dir)
            yield (abs_p, era)

def main():
    ap = argparse.ArgumentParser(description='Find HTCondor logs with non-zero exit codes.')
    ap.add_argument('base_dir', help='Start directory (e.g. .../analysis/2025Sep25_CheckMuonGenFlav)')
    ap.add_argument('--eras', nargs='*', default=None, help='Limit to era names (e.g. 2016preVFP 2016postVFP 2017 2018)')
    ap.add_argument('--pattern', default='l_*.log', help='Log filename pattern (default: l_*.log)')
    ap.add_argument('--no-summary', action='store_true', help='Disable the detailed summary per era')
    ap.add_argument('--filelist-root', default=DEFAULT_FILELIST_ROOT, help=f'Root directory of filelists (default: {DEFAULT_FILELIST_ROOT})')
    ap.add_argument('--expected-json', default=DEFAULT_EXPECTED_JSON, help=f'Path to cached expected counts JSON (default: {DEFAULT_EXPECTED_JSON})')
    ap.add_argument('--refresh-expected', action='store_true', help='Rescan filelists and refresh the cached expected counts JSON')
    ap.add_argument('--no-log', action='store_true', help='Do not save output to a log file (print to stdout only)')
    ap.add_argument('--log-path', default=None, help='Explicit output log file path (default: auto-derived from base_dir)')
    args = ap.parse_args()

    # Set up tee writer to save output to a log file alongside printing to stdout
    tee = None
    if not args.no_log:
        log_path = args.log_path if args.log_path else derive_log_path(args.base_dir)
        os.makedirs(os.path.dirname(log_path), exist_ok=True)
        tee = TeeWriter(log_path)
        sys.stdout = tee

    # Load or compute expected job counts per era/subprocess
    expected_counts = None
    if not args.refresh_expected:
        expected_counts = load_expected_jobs_json(args.expected_json)
    if expected_counts is None:
        expected_counts = scan_filelists_to_expected(args.filelist_root, args.eras)
        save_expected_jobs_json(expected_counts, args.expected_json)

    if args.eras:
        expected_counts = {era: expected_counts.get(era, {}) for era in args.eras}

    known_subprocs_per_era = {era: set(subprocs.keys()) for era, subprocs in expected_counts.items()}

    # Dictionary to track stats per era
    era_stats = defaultdict(lambda: {
        'found_total': 0,
        'failed': 0,
        'unknown': 0,
        'failures': [],
        'subproc_stats': defaultdict(lambda: {'found': 0, 'failed': 0, 'unknown': 0})
    })

    for log_path, era in iter_logs(args.base_dir, args.pattern, args.eras):
        era_stats[era]['found_total'] += 1
        known_subprocs = known_subprocs_per_era.get(era, set())
        subproc = extract_subprocess_from_path(log_path, args.base_dir, era, known_subprocs)
        
        try:
            with open(log_path, 'r', errors='ignore') as f:
                text = f.read()
        except Exception:
            print(f'{os.path.abspath(log_path)} || [read-error]')
            era_stats[era]['failed'] += 1
            era_stats[era]['failures'].append((log_path, 'read-error'))
            era_stats[era]['subproc_stats'][subproc]['found'] += 1
            era_stats[era]['subproc_stats'][subproc]['failed'] += 1
            continue

        status, code, extra = parse_exit_status(text)
        if status == 'fail':
            era_stats[era]['failed'] += 1
            if code is not None:
                print(f'{log_path} || exit-code: {code}')
                era_stats[era]['failures'].append((log_path, f'exit-code: {code}'))
            elif extra:
                kind, val = extra
                if kind == 'signal' and val is not None:
                    print(f'{log_path} || abnormal signal={val}')
                    era_stats[era]['failures'].append((log_path, f'signal: {val}'))
                else:
                    print(f'{log_path} || abnormal')
                    era_stats[era]['failures'].append((log_path, 'abnormal'))
            else:
                print(f'{log_path} || failure')
                era_stats[era]['failures'].append((log_path, 'failure'))
            era_stats[era]['subproc_stats'][subproc]['found'] += 1
            era_stats[era]['subproc_stats'][subproc]['failed'] += 1
        elif status == 'unknown':
            print(f'{log_path} || no-exit-code')
            era_stats[era]['unknown'] += 1
            era_stats[era]['failures'].append((log_path, 'no-exit-code'))
            era_stats[era]['subproc_stats'][subproc]['found'] += 1
            era_stats[era]['subproc_stats'][subproc]['unknown'] += 1
        else:
            era_stats[era]['subproc_stats'][subproc]['found'] += 1

    # Print detailed summary per era (now default)
    if not args.no_summary:
        print('\n' + '='*60)
        print('SUMMARY PER ERA')
        print('='*60)
        
        total_expected_jobs = 0
        total_failed = 0

        all_eras = sorted(set(expected_counts.keys()) | set(era_stats.keys()))

        for era in all_eras:
            stats = era_stats[era]
            expected_by_subproc = expected_counts.get(era, {})
            expected_total = sum(expected_by_subproc.values())
            total_expected_jobs += expected_total
            total_failed += stats['failed'] + stats['unknown']

            print(f'\n{"-"*60}')
            print(f'Era: {era}')
            print(f'Failed jobs: {stats["failed"] + stats["unknown"]} / {expected_total}')

            mismatches = []
            subproc_stats = stats['subproc_stats']
            all_subprocs = sorted(set(expected_by_subproc.keys()) | set(subproc_stats.keys()))
            for sp in all_subprocs:
                exp = expected_by_subproc.get(sp, 0)
                found = subproc_stats[sp]['found'] if sp in subproc_stats else 0
                if exp != found:
                    missing = exp - found if exp > found else 0
                    extra = found - exp if found > exp else 0
                    mismatches.append((sp, exp, found, missing, extra))
            if mismatches:
                print('Mismatched subprocess log counts (expected vs found):')
                for sp, exp, found, missing, extra in mismatches:
                    line = f'  {sp}: expected={exp} found={found}'
                    if missing:
                        line += f' missing={missing}'
                    if extra:
                        line += f' extra={extra}'
                    print(line)

            if stats['failures']:
                print('Job lists:')
                for path, reason in stats['failures']:
                    print(f'  {path} || {reason}')

        print(f'\n{"="*60}')
        print(f'TOTAL: {total_failed} failed / {total_expected_jobs} expected jobs')
        print('='*60)

    # Close tee and print where the log was saved
    if tee is not None:
        sys.stdout = tee._stdout
        tee.close()
        saved_path = args.log_path if args.log_path else derive_log_path(args.base_dir)
        print(f'\n[Info] Log saved to: {saved_path}')

    sys.exit(1 if any(s['failed'] + s['unknown'] > 0 for s in era_stats.values()) else 0)

if __name__ == '__main__':
    main()