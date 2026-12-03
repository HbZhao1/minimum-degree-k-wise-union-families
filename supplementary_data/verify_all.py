#!/usr/bin/env python3
"""Verify every finite certificate used in the three-wise degree theorem.

Run: python3 -I -S verify_all.py --jobs 4
Requires Python 3.10+ and a C++17 compiler (g++ or c++).
No optimization, numerical, or third-party Python package is required.
The analytic reductions and local-to-global identities are given in the accompanying manuscript.
"""
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from pathlib import Path
import argparse
import hashlib
import json
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent


def read_certificate(entry):
    path = HERE / entry['file']
    assert path.parent == HERE
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == entry['sha256'], entry['file']
    return json.loads(raw)


def main():
    if sys.flags.optimize:
        raise SystemExit('Do not use -O: assertions implement exact acceptance checks.')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1,
                        help='parallel processes for the ten preliminary certificates')
    args = parser.parse_args()
    assert args.jobs >= 1
    start = time.monotonic()
    preliminary = json.loads((HERE / 'daykin_lit_twocolor_manifest_507_8000.json').read_text())
    coverage = json.loads((HERE / 'daykin_complete_coverage_manifest.json').read_text())
    entries = preliminary['certificates']
    assert len(entries) == 10
    assert coverage['bootstrap_files'] == [entry['file'] for entry in entries]
    certificates = [read_certificate(entry) for entry in entries]

    # All parameter dependencies are checked in order, with rational endpoints.
    first, high = certificates[:2]
    assert F(first['t']) == F(1289, 10000)
    assert [F(first['lower']), F(first['upper'])] == [F(3, 20), F(1, 4)]
    assert F(high['t']) == F(1, 8)
    assert list(map(F, high['density_interval'])) == [F(9, 40), F(1, 4)]
    upper = F(1289, 10000)
    for cert in certificates[2:5]:
        assert F(cert['lower']) == F(1, 8) and F(cert['upper']) == upper
        assert cert['kind'] == 'p_bound'
        assert F(cert['bound']) < upper
        upper = F(cert['bound'])
    assert upper == F(637, 5000)
    endpoint = F(7, 40)
    for index, cert in enumerate(certificates[5:]):
        assert F(cert['lower']) == F(1, 8) and F(cert['upper']) == upper
        lo, hi = map(F, cert['q_interval'])
        assert lo == endpoint and hi > lo
        endpoint = hi
        if index == 0:
            assert cert.get('kind') != 'p_bound'
        else:
            assert cert['kind'] == 'p_bound'
            assert F(cert['bound']) == F(507, 4000)
    assert endpoint == F(13, 40)
    assert F(7, 8) * F(7, 40) - F(7, 40)**2 - F(1, 8) == -F(1, 400)
    assert F(9, 20) - F(1, 8) == F(13, 40)

    intervals = coverage['intervals']
    assert len(intervals) == 21
    assert list(map(F, coverage['cover'])) == [F(9, 40), F(13, 40)]
    assert list(map(F, coverage['p_interval'])) == [F(1, 8), F(507, 4000)]
    assert F(coverage['uniform_negative_margin']) == F(1, 10**9)
    endpoint = F(9, 40)
    for entry in intervals:
        cert = read_certificate(entry)
        assert cert['kind'] == 'rank5_extendibility_farkas'
        assert F(cert['lower']) == F(1, 8) and F(cert['upper']) == F(507, 4000)
        lo, hi = map(F, cert['q_interval'])
        assert lo == endpoint and hi > lo
        endpoint = hi
        assert entry['q_interval'] == cert['q_interval']
        assert entry['lower'] == cert['lower'] and entry['upper'] == cert['upper']
        assert entry['maximum_deck_numerator'] == cert['maximum_deck_numerator']
        assert entry['deck_denominator'] == cert['deck_denominator']
        assert F(entry['bound']) == F(cert['bound']) < 0
        assert F(cert['bound']) <= -F(1, 10**9)
        assert F(cert['maximum_deck_numerator'], cert['deck_denominator']) <= F(cert['bound'])
    assert endpoint == F(13, 40)
    print('Checked all 31 certificate hashes, the noncircular dependency chain, and exact closed-interval coverage.', flush=True)

    logs = []
    def record(message):
        print(message, end='', flush=True)
        logs.append(message)
        (HERE / 'verification.txt').write_text(''.join(logs))

    def verify_preliminary(entry):
        command = [sys.executable, '-I', '-S', str(HERE / entry['verifier']), str(HERE / entry['file'])]
        result = subprocess.run(command, cwd=HERE, stdout=subprocess.PIPE,
                                stderr=subprocess.STDOUT, text=True)
        return entry['file'], result.returncode, result.stdout

    with ThreadPoolExecutor(max_workers=args.jobs) as executor:
        for filename, code, output in executor.map(verify_preliminary, entries):
            record('\n' + filename + '\n' + output)
            if code:
                raise SystemExit(code)

    # One independent reconstruction is shared across the 21 final certificates.
    command = [sys.executable, '-I', '-S', str(HERE / 'daykin_structure_verify_extend.py')]
    command.extend(str(HERE / entry['file']) for entry in intervals)
    record('\nVerifying all 21 final certificates from reconstructed finite data.\n')
    with subprocess.Popen(command, cwd=HERE, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, bufsize=1) as process:
        for line in process.stdout:
            record(line)
        code = process.wait()
    if code:
        raise SystemExit(code)
    record('\nALL 31 CERTIFICATES VERIFIED.\n'
           'The finite certificate chain excludes p >= 1/8 in the all-pairs branch.\n'
           'Together with the analytic reductions in the accompanying manuscript, this proves\n'
           'delta(F) <= 2^(n-4) for every three-wise union family and every n >= 1.\n'
           f'Elapsed time: {time.monotonic() - start:.1f} seconds.\n')


if __name__ == '__main__':
    main()
