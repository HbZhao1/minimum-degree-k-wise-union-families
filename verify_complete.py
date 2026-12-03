#!/usr/bin/env python3
"""Reconstruct all 31 Daykin certificates, then check their stability margins.

Requires Python 3.10+ and a C++17 compiler. Uses only the Python standard
library. Run with assertions enabled, preferably python3 -I -S.
"""
import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import time


def main():
    if sys.version_info < (3, 10):
        raise SystemExit('Python 3.10 or newer is required.')
    if not __debug__:
        raise SystemExit('Assertions must be enabled. Do not use Python -O.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=4,
                        help='Parallel jobs for the preliminary certificates.')
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error('--jobs must be positive')
    root = Path(__file__).resolve().parent
    logs = root / 'verification_logs'
    logs.mkdir(exist_ok=True)
    steps = [
        ('core_certificates', root / 'supplementary_data',
         [sys.executable, '-I', '-S', 'verify_all.py', '--jobs', str(args.jobs)],
         'Full reconstruction of finite configurations, moment counts, '
         '31 rational certificate inequalities, and parameter coverage.'),
        ('gap_robustness', root,
         [sys.executable, '-I', '-S', 'verify_gap_robustness.py', '--source',
          'supplementary_data', '--exponent', '40', '--output',
          str(logs / 'gap_robustness_40.json')],
         'Exact perturbation bounds for all 31 certificates at epsilon=2^-40, '
         'using the original margins reconstructed in the preceding step.'),
    ]
    start = time.monotonic()
    report = {
        'status': 'running',
        'started_at_utc': datetime.now(timezone.utc).isoformat(),
        'python_version': sys.version.split()[0],
        'driver_sha256': sha256(Path(__file__).read_bytes()).hexdigest(),
        'arithmetic': 'All mathematical acceptance checks use exact integers '
                      'or rational numbers. Elapsed times are descriptive.',
        'runs': [],
    }
    report_path = logs / 'verification_summary.json'
    def save():
        report['elapsed_seconds'] = round(time.monotonic() - start, 3)
        report_path.write_text(json.dumps(report, indent=2) + '\n')
    save()
    for name, cwd, command, scope in steps:
        print(f'Running {name}: {scope}', flush=True)
        step_start = time.monotonic()
        log = logs / f'{name}.log'
        with log.open('w') as stream:
            result = subprocess.run(command, cwd=cwd, stdout=stream,
                                    stderr=subprocess.STDOUT, check=False)
        run = {
            'name': name, 'scope': scope, 'returncode': result.returncode,
            'status': 'passed' if result.returncode == 0 else 'failed',
            'elapsed_seconds': round(time.monotonic() - step_start, 3),
            'log': log.name, 'log_sha256': sha256(log.read_bytes()).hexdigest(),
        }
        report['runs'].append(run)
        if result.returncode:
            report['status'] = 'failed'
            save()
            raise SystemExit(f'{name} failed. See {log}')
        save()
        print(f'{name}: PASSED', flush=True)
    report['status'] = 'passed'
    report['completed_at_utc'] = datetime.now(timezone.utc).isoformat()
    save()
    print('ALL 31 CERTIFICATES AND ALL 31 STABILITY CHECKS PASSED.', flush=True)


if __name__ == '__main__':
    main()
