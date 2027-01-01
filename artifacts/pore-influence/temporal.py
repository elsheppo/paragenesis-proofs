"""Use frozen controls selected before this experiment. Never retune on a fine replay."""
from pathlib import Path
from steer import folder, out, SEEDS
from os import environ
import sys
import subprocess

HELD=[811,907,1009,1103]
FRESH=[1229,1301,1409,1511]
def quadrant(seed):
    return (SEEDS+HELD+FRESH).index(seed)%4

run = folder/'time'
run.mkdir(exist_ok=True)
def path(seed,code,cold=False,fine=False):
    return run/f'{seed}-{"fine" if fine else "coarse"}-{"cold" if cold else "warm"}-{code}.csv'


def measure(seed, codes, cold=False, fine=False):
    keys = ((out if seed in SEEDS else run)/f'{seed}.plan').read_text().splitlines()
    loss, = [row.split('=')[1] for row in keys if row.startswith('loss=')]
    for code in codes:
        assert len(code) in (4,6) and set(code)<=set("01")
        f=path(seed,code,cold,fine)
        if f.exists():
            assert len(f.read_text().splitlines())==len(code)
            continue
        cmd=[str(folder/('pulses-fine' if fine else 'pulses')),str(seed),str(quadrant(seed)),str(int(cold)),loss,code]
        raw=subprocess.check_output(cmd,text=True,env=dict(environ,RAYON_NUM_THREADS='3',PORE_FRAMES=str(run)))
        assert len(raw.splitlines())==len(code)
        f.write_text(raw)


if __name__=='__main__':
    measure(int(sys.argv[1]),sys.argv[4:],sys.argv[2]=='cold',sys.argv[3]=='fine')
