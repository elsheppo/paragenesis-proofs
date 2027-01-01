"""Choose interventions using only pre-growth fields, and record scores before replay."""
import csv
import os
from pathlib import Path
import random
import subprocess
import sys

folder = Path(os.environ.get("PORE_INFLUENCE_DATA", Path(__file__).resolve().parent/"data"))
def run(seed, mode, ids=()):
    return subprocess.check_output(['./run.sh', str(seed), mode, *map(str, ids)], text=True)


def choose(seed, source):
    rows = {int(k): (float(f), float(s)) for _, k, n, f, s in csv.reader(source.splitlines())}
    flux = lambda k: rows[k][0]
    score = lambda k: rows[k][1]
    strength = lambda k: abs(score(k))
    order = sorted(rows,key=strength)
    quiet = order[:len(order)//2]
    selected = dict(predicted=order[-1], flow=max(rows,key=flux), gain=max(rows,key=score),
                    loss=min(rows,key=score), typical=order[len(order)//2])
    for j,k in enumerate(random.Random(23917+seed).sample(sorted(rows),6)):
        selected[f'random{j}']=k
    return rows, selected, quiet


def screen(seed):
    source = run(seed,'plan')
    (folder/f'{seed}.csv').write_text(source)
    rows, selected, quiet = choose(seed, source)
    print(f'Seed {seed} candidate count {len(rows)}', selected)
    for name, k in selected.items():
        print(name,k,*rows[k])
    (folder/f'{seed}.picks').write_text(' '.join(str(k) for k in dict.fromkeys(selected.values())))
    interval = run(seed,'group',quiet)
    (folder/f'{seed}.group').write_text(interval)
    print('joint test',interval)


def replay(seed):
    ids=list(map(int,(folder/f'{seed}.picks').read_text().split()))
    path=folder/f'{seed}.truth'
    raw=run(seed,'run',ids)
    path.write_text(raw)
    print(raw)


if __name__ == '__main__':
    op = {'screen':screen,'replay':replay}[sys.argv[1]]
    for arg in sys.argv[2:]:
        op(int(arg))
