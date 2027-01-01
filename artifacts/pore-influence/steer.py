"""Plan all four comparisons before running any interventions."""
import hashlib
import os
from pathlib import Path
import random
import sys
from screen import folder, run, choose

SEEDS = [401, 503, 607, 709]
out = folder / 'steering'
out.mkdir(exist_ok=True)
def plan(seed, quadrant):
    source=run(seed,'plan')
    (out/f'{seed}.csv').write_text(source)
    rows,_,quiet=choose(seed,source)
    ordered = sorted(rows,key=lambda k:rows[k][1])
    selections=dict(gain=ordered[-16:],loss=ordered[:16],
                    flow=sorted(rows,key=lambda k: rows[k][0])[-16:],
                    random=random.Random(23917+seed).sample(sorted(rows),16),
                    quiet=quiet[:len(ordered)//4])
    args = [name+'='+','.join(map(str, ids)) for name,ids in selections.items()]
    assert all(rows[k][1]>0 for k in selections['gain'])
    assert all(rows[k][1]<0 for k in selections['loss'])
    print(f'seed {seed} quadrant {quadrant} candidates {len(rows)}')
    (out/f'{seed}.plan').write_text('\n'.join(args)+'\n')


if __name__=='__main__':
    for quadrant,seed in enumerate(SEEDS):
        os.environ['PORE_QUADRANT']=str(quadrant)
        if sys.argv[1]=='plan':
            plan(seed,quadrant)
        elif sys.argv[1]=='run':
            args=(out/f'{seed}.plan').read_text().splitlines()
            raw=run(seed,'batch',args)
            (out/f'{seed}.truth').write_text(raw)
            print(raw)
        else:
            raise ValueError(sys.argv[1])
