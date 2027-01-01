"""Rebuild all scientific evidence locally. No remote account or GPU needed."""
from hashlib import sha256
from concurrent.futures import ThreadPoolExecutor
from csv import DictReader
from pathlib import Path
import os
import json
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
os.chdir(ROOT)
OUT = ROOT / 'out'
OUT.mkdir(exist_ok=True)
CARGO = ['cargo', '+1.95.0']
BUILD = ['--release', '--locked', '--offline']


def run(name, *args):
    print(name, flush=True)
    output = OUT / name
    with output.open('w') as stdout, (OUT / (name + '.log')).open('w') as stderr:
        result = subprocess.run(args, stdout=stdout, stderr=stderr)
    if result.returncode:
        print(output.read_text()[-1500:])
        print((OUT / (name + '.log')).read_text()[-2000:])
        result.check_returncode()
    return output.read_text().splitlines()


def example(name, label=None, *args):
    return run(label or name + '.tsv', *CARGO, 'run', *BUILD, '--example', name, '--', *map(str, args))


def require(check, message):
    if not check:
        raise RuntimeError(message)


def check_walks(rows, label, expected, *cols):
    scores = [abs(float(r[c])) for r in map(str.split, rows)
              if r[0] == label and r[1] in ('D2','D3') for c in cols]
    require(len(scores) == expected and all(z < 5 for z in scores), label + ' comparison')
    print(f'{label} probes {expected}, max |z| {max(scores)}')


def creator():
    tests = [
        ('creator_scale', 'creator_scale'),
        ('creator_packed', 'creator_scale', '--packed'),
        ('creator_contact', 'creator_feedback', 'scale'),
        ('creator_slice', 'creator_slice'),
        ('creator_challenge', 'creator_challenge'),
        ('creator_feedback', 'creator_feedback'),
        ('creator_plane_test', 'creator_challenge', '--planes'),
        ('creator_composed', 'creator_challenge', '--composed'),
        ('creator_slice_huge', 'creator_slice', '--huge'),
        ('loop_wash', 'loop_wash'),
        ('loop_attack', 'loop_attack'),
        ('loop_film', 'loop_attack', '--film'),
        ('loop_scale', 'loop_scale'),
        ('loop_implicit', 'loop_implicit'),
        ('loop_green', 'loop_green'),
        ('loop_meter', 'loop_meter'),
        ('loop_length', 'loop_length'),
        ('loop_hard', 'loop_hard'),
        ('loop_quenched', 'loop_implicit', '--quenched'),
        ('loop_axes', 'loop_axes'),
        ('loop_static_scale', 'loop_green', '--quenched'),
        ('loop_joined', 'loop_joined'),
        ('loop_joined_scale', 'loop_joined', '--scale'),
    ]
    for table, exe, *args in tests:
        output = table + '.tsv'
        example(exe, output, *args)
        require((OUT/output).read_bytes() == (ROOT/'evidence'/output).read_bytes(),
                'Creator evidence mismatch ' + table)
    for exe, table, args in [
            ('creator_scale', 'creator_scale', []),
            ('creator_scale', 'creator_packed', ['--packed']),
            ('creator_slice', 'creator_slice', [])]:
        label = table + '_filled.tsv'
        example(exe, label, *args, '--materialize')
        require((OUT/label).read_bytes() == (OUT/(table + '.tsv')).read_bytes(),
                'jumped and sequential tapes differ ' + table)
    with TemporaryDirectory(dir=OUT) as tmp:
        for mode in ['points', 'sections', 'contacts', 'loops']:
            driver = 'loop_replay' if mode == 'loops' else 'creator_replay'
            path = Path(tmp) / (mode + '.rock')
            pin, = example(driver, mode + '.pin', 'store' if mode == 'loops' else mode, path)
            raw = path.read_bytes()
            require(sha256(raw[:-32]).hexdigest() == raw[-32:].hex() == pin, 'pin mismatch')
            forward = example(driver, mode + '.forward', 'forward', path)
            reverse = example(driver, mode + '.reverse', 'reverse', path)
            require(len(forward) == (9 if mode == 'loops' else 6) and forward == reverse, 'order dependence in ' + mode)
            for broken in [raw[:-1], raw[:20]+bytes([raw[20]^1])+raw[21:]]:
                path.write_bytes(broken)
                proc = subprocess.run([*CARGO, 'run', *BUILD, '--example', driver,
                                       '--', 'reverse', path], capture_output=True)
                require(proc.returncode != 0 and not proc.stdout and
                        b'panicked' in proc.stderr and
                        (b'changed seed' in proc.stderr or b'assertion' in proc.stderr),
                        'damaged archive accepted or unexpected failure')
            print(f'{mode} replayed {len(raw)} bytes in both orders, rejected both bad archives')


def active(receipts=False):
    flags = ['--receipts'] if receipts else (['--extended'] if '--extended' in sys.argv[1:] else [])
    for suite in ['verify-active.py', 'verify-allot.py', 'check-cuts.py', 'check-slabs.py']:
        extra = ['--reuse-build'] if suite == 'check-slabs.py' and not receipts else []
        subprocess.run([sys.executable, 'scripts/' + suite, *flags, *extra], check=True)


def verify():
    run('govern.log', sys.executable, 'govern.py')
    if '--growth-receipts' in sys.argv[1:]:
        import runpy
        require(sys.argv[1:] == ['--growth-receipts'], 'use --growth-receipts alone')
        current = runpy.run_path(str(ROOT / 'govern.py'))['source']()
        record = (ROOT / 'climb.tsv').read_text().splitlines()[-1].split('\t')
        require(record[3] == current, 'source differs from the last governed iteration')
        active(receipts=True)
        print(f'Rechecked formation records and source for governed round {record[0]}.')
        return
    run('format.log', *CARGO, 'fmt', '--', '--check')
    run('clippy.log', *CARGO, 'clippy', *BUILD, '--all-targets', '--', '-D', 'warnings')
    run('tests.log', *CARGO, 'test', *BUILD, '--all-targets', '--', '--include-ignored', '--test-threads=1')
    run('doctests.log', *CARGO, 'test', *BUILD, '--doc')
    if '--active' in sys.argv[1:]:
        active()
        return
    creator()
    if '--creator' in sys.argv[1:]:
        return
    subprocess.run([sys.executable, 'scripts/verify-skip.py'], check=True)
    active()
    subprocess.run([sys.executable, 'scripts/verify-inquiry.py', *[flag for flag in ('--extended', '--chip') if flag in sys.argv[1:]]], check=True)
    for name in ['reference', 'screening', 'pilot', 'ensemble', 'scale', 'manifold', 'holdout']:
        example(name, 'pilot.txt' if name == 'pilot' else 'reference.txt' if name == 'reference' else None)
    example('challenge', 'challenge-final.md')
    example('topology', 'topology.txt', 4096)
    walks = example('walk', 'walk.tsv', 262144)
    check_walks(walks, 'mode', 30, 11)
    check_walks(walks, 'motion', 52, 8, 12)
    check_walks(walks, 'cache', 32, 9)
    check_walks(example('walk', 'tail.tsv', 8388608, 'tail'), 'tail', 2, 7)
    # These five independent boundary solves use one CPU core each.
    profile = 'nonplanar-profile.tsv'
    with ThreadPoolExecutor(max_workers=min(5, int(os.environ.get('CM_VERIFY_JOBS','5')))) as pool:
        runs = [pool.submit(example, 'nonplanar', *args) for args in [
            ('local.tsv',), ('live.tsv','--live'), ('pinch.tsv','--pinch'),
            (profile, '--profile', 256), ('corner-bem.tsv', '--corner')]]
        for completed in runs:
            completed.result()
    bem = runs[-1].result()
    probe = example('profile_walk', 'probe.tsv', OUT/profile, 524288, 1, 51757)
    require(len(probe) == 13 and all(abs(float(row.split()[9])) < 5 for row in probe[1:]), 'polygon walk')
    corner = example('profile_walk', 'corner-walk.tsv', OUT/profile, 16777216, 4, 53517, 'corner')
    target = {'first':'243','extent':'32','spread':'1','ports':'192'}
    matches = [float(row['c']) for row in DictReader(bem, delimiter='\t')
               if all(row[key] == value for key,value in target.items())]
    require(len(matches) == 1, 'refined inlet row absent or ambiguous')
    ref = matches[0]
    mean, se = map(float,corner[1].split()[7:9])
    print(f'Corner mean {mean}, SE {se}, refined BEM {ref}, |z| {abs(mean-ref)/se:.3f}')
    require(0 < se < 1e-4 and abs(mean-ref) < 5*se, 'refined inlet check')
    example('inspect', 'viewer.txt')
    for row in (OUT/'SHA256SUMS').read_text().splitlines():
        pin,filename=row.split()
        archive = OUT / filename
        require(sha256(archive.read_bytes()).hexdigest()==pin, 'incorrect archive pin')
        replay = example('read', filename + '.replay', archive, pin, 500)
        require(json.loads(replay[0])['seed'] == json.loads(archive.read_bytes())['seed'], 'replay identity')
    if '--browser' in sys.argv[1:]:
        run('browser.log', 'node', 'scripts/browser-check.cjs')
    print('Scientific checks passed. See out/ for measured outputs.')


if __name__ == '__main__':
    verify()
