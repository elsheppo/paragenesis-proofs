#!/usr/bin/env python3
"""Synthetic SKIP_HOST checks. Pass pristine scripts/skip_gpu.cu as the argument."""
from array import array
from hashlib import sha256
from math import ceil, fsum, isfinite
from pathlib import Path
import subprocess
import sys
import tempfile

SOURCE_SHA = '5380b20252592d1c2ae7c3ff6cf1279304d07ab0b6aa97e453726929092c39cc'
source = Path(sys.argv[1]).read_bytes()
assert sha256(source).hexdigest() == SOURCE_SHA
active = Path(__file__).with_name('skip_active.cu').read_bytes()
original = source.decode()
trace = original.replace('struct Pulse {', 'struct Pulse { int mark;').replace(
    'std::cin >> pulse.duration', 'std::cin >> pulse.duration >> pulse.mark')
# Dump only the start and end m fields to stderr from the pristine host law.
dump = 'std::cerr.write(reinterpret_cast<const char *>(cube.m), sizeof(double) * size);'
trace = trace.replace('apply(size, Advance{', 'if (step == pulse.mark) ' + dump + '\n            apply(size, Advance{')
trace = trace.replace('apply(groups, Inventory{', 'if (pulse.mark == steps) ' + dump + '\n        ' + dump + '\n        apply(groups, Inventory{')
assert trace.count(dump) == 3


def build(path, code):
    subprocess.run(['c++', '-O3', '-std=c++17', '-ffp-contract=off', '-DSKIP_HOST',
                    '-x', 'c++', '-', '-o', path], input=code, check=True)


def run(exe, case):
    result = subprocess.run([exe], input=case.encode(), capture_output=True, check=True)
    return [row.split(b'\t') for row in result.stdout.splitlines()], result.stderr


def check(n, pulses, tmp):
    header = f'{n} 73 {len(pulses)}\n'
    plain = marked = header
    for duration, mark, mode in pulses:
        k = ceil(duration * (10*n*n + 256))
        assert 0 <= mark <= k
        feeds = []
        for i in range(24):
            if mode == 'cofeed':
                fields = (1, 1, i / 24)
            elif mode == 'mixed':
                fields = (1, 0.4, 0.75) if i < 4 else ((0.1, 0.9, 0.25) if i < 8 else (-1, -1, -1))
            elif mode == 'wash':
                fields = (0, 0, 0)
            elif mode == 'closed':
                fields = (-1, -1, -1)
            else:
                raise ValueError(mode)
            feeds.extend(map(str, fields))
        plain += f'{duration:.17g} ' + ' '.join(feeds) + '\n'
        marked += f'{duration:.17g} {mark} ' + ' '.join(feeds) + '\n'
    base, _ = run(tmp/'base', plain)
    actual, _ = run(tmp/'active', marked)
    ref, raw = run(tmp/'trace', marked)
    assert len(actual) == len(base) == len(pulses)
    assert base == ref == [row[:76] for row in actual]
    assert all(len(row) == 79 for row in actual)
    fields = memoryview(raw).cast('d')
    N = n**3
    assert len(fields) == len(pulses)*2*N
    maxerr = 0
    for p, ((duration, mark, mode), row) in enumerate(zip(pulses, actual)):
        k = ceil(duration * (10*n*n + 256))
        before = fields[2*p*N:(2*p+1)*N]
        after = fields[(2*p+1)*N:(2*p+2)*N]
        delta = array('d', (4*(v-u) for u, v in zip(before, after)))
        signed = fsum(delta)/N
        expected = (0.5*fsum(abs(x-signed) for x in delta)/N, fsum(map(abs, delta))/N, signed)
        values = tuple(map(float, row[76:]))
        assert all(isfinite(x) for x in values)
        err = max(abs(x-y) for x, y in zip(values, expected))
        assert err < 2e-14, (n, p, expected, values)
        maxerr = max(maxerr, err)
        if mark == k:
            assert values == (0., 0., 0.)
        if mark == 0:
            prior = float(actual[p-1][75]) if p else 0.
            assert abs(signed - (float(row[75]) - prior)) < 2e-14
        if p == 0 and mode == 'cofeed':
            assert values[0] > 0 and values[2] > 0
        print(f'n={n:2} {mode:6} j={mark:3}/{k:3}  W={values[0]:.9g} abs={values[1]:.9g} signed={values[2]:.9g}')
    print(f'{len(pulses)} original 76-column rows identical. Max added-column error {maxerr:.3g}.')
    for j in (-1, ceil(pulses[0][0] * (10*n*n+256))+1):
        invalid = marked.splitlines()
        tokens = invalid[1].split()
        tokens[1] = str(j)
        invalid[1] = ' '.join(tokens)
        bad = subprocess.run([tmp/'active'], input='\n'.join(invalid).encode(), capture_output=True)
        assert bad.returncode != 0 and b'first skipped step' in bad.stderr and not bad.stdout


with tempfile.TemporaryDirectory(dir=Path(__file__).parent) as directory:
    work = Path(directory)
    build(work/'base', source)
    build(work/'active', active)
    build(work/'trace', trace.encode())
    check(8, [(.06, 0, 'cofeed'), (.06, 23, 'mixed'), (.06, 54, 'wash'),
              (.2, 15, 'wash'), (.2, 0, 'wash'), (.06, 53, 'closed')], work)
    check(64, [(64/41216, 0, 'cofeed'), (24/41216, 11, 'cofeed'),
               (5/41216, 5, 'closed')], work)
